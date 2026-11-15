#!/bin/bash
# testSubmitSamplePoints.sh ####
#
# submit_UncertaintyAnalysisLevante.sh --samplePointsFile runs the points of a
# csv: the row count sets numSample, a frida_info file of its parameters goes to
# FRIDA-info/, the points and the Case labels to the output folder. Resubmitting
# the same command resumes the run, a different csv under the same name stops.
#
# Runs in a copy of the repository with a stand-in model, stella and sbatch, as
# the submit script writes its scripts into the repository and runs the model.
#
# Run from the repository root:
#   bash developmentTools/testSubmitSamplePoints.sh

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
repo="$tmp/repo"
mkdir -p "$repo" "$tmp/bin"
git ls-files -z --cached --others --exclude-standard | tar --null -T - -cf - | tar -C "$repo" -xf -

mkdir -p "$repo/fixtureModel"
echo 'a model' > "$repo/fixtureModel/FRIDA.stmx"
printf 'Variable,Value,Min,Max\n"p.a[1]",2,0,10\n"p.b[1]",5,0,10\n' > "$repo/fixtureModel/Parameter Info.csv"
# a model from before Parameter Info.csv, config.R then reads FRIDA-info/frida_info_preV3.csv
mkdir -p "$repo/fixtureModelPreV3"
echo 'an older model' > "$repo/fixtureModelPreV3/FRIDA.stmx"
printf 'Variable,No Sensi,Value,Min,Max\n"p.a[1]",0,1.5,0,10\n"p.b[1]",0,3.5,0,10\n' > "$repo/FRIDA-info/frida_info_preV3.csv"
mkdir -p "$repo/Stella_Simulator_Linux"
printf '#!/bin/sh\nexit 0\n' > "$repo/Stella_Simulator_Linux/stella_simulator"
chmod +x "$repo/Stella_Simulator_Linux/stella_simulator"
# the package check of the submit script needs every package of a run, which
# runPrepareSamplePoints.R does not
echo 'invisible(TRUE)' > "$repo/initialise.R"
printf 'FRIDA.FQN\nGDP.Real GDP in 2021c[1]\n' > "$repo/FRIDA-info/frida_extra_variables_to_export_list.csv"
printf '#!/bin/sh\necho Submitted batch job 1\n' > "$tmp/bin/sbatch"
chmod +x "$tmp/bin/sbatch"
export PATH="$tmp/bin:$PATH"

printf 'Case,p.a[1],p.b[1]\nA:1,1,2\nB:1,3,4\nA_B[p.a[1]]:1,3,2\n' > "$repo/pts.csv"
printf 'p.a[1],p.b[1]\n1,2\n3,4\n' > "$repo/ptsNoCase.csv"

ok=0
fail=0
check(){
	if eval "$2"; then echo "  ok   $1"; ok=$((ok+1)); else echo "  FAIL $1"; fail=$((fail+1)); fi
}
submit(){
	(cd "$repo" && ./submit_UncertaintyAnalysisLevante.sh --frida fixtureModel --plt false --drs false "$@") > "$tmp/log" 2>&1
	local status=$?
	{ echo "=== submit $*"; cat "$tmp/log"; } >> "$tmp/allLogs"
	return $status
}

expID=spTest-S3-policy_EMB-ClimateFeedback_On-ClimateSTAOverride_Off
out="$repo/workOutput/$expID"

echo 'a csv with Case'
submit --samplePointsFile pts.csv -n 99 -s spTest
check 'the submit succeeds' "[ $? -eq 0 ]"
check 'numSample comes from the csv, not -n' "[ -d '$out' ]"
check 'the ignored -n is noted' "grep -q '^Note: -n 99 ignored' '$tmp/log'"
check 'and numSample is not printed again' "! grep -q 'numSample' '$tmp/log'"
check 'the points are in the output folder' "[ -f '$out/suppliedSamplePoints.RDS' ]"
check 'the Case labels too, one per run' \
	"[ \"\$(zcat '$out/runCases.csv.gz' | head -1)\" = 'id,Case' ] && [ \$(zcat '$out/runCases.csv.gz' | wc -l) -eq 4 ]"
check 'the frida_info of the points is in FRIDA-info' "[ -f '$repo/FRIDA-info/$expID-samplePointsParms.csv' ]"
config="$repo/${expID}_config.R"
check 'the config runs 3 samples' "grep -q '^numSample <- 3$' '$config'"
check 'from the csv' "grep -qF \"name.samplePointsFile <- 'pts.csv'\" '$config'"
check 'with its frida_info as info file' "grep -qF \"name.frida_info <- '$expID-samplePointsParms.csv'\" '$config'"
check 'and as external ranges' "grep -qF \"name.frida_external_ranges <- '$expID-samplePointsParms.csv'\" '$config'"
check 'notes on its parameters go to the output folder' "grep -qF 'p.b[1]' '$out/samplePointsNotes.csv'"
check 'the console points to them instead of listing them' \
	"[ \$(grep -c 'samplePointsNotes.csv' '$tmp/log') -eq 1 ] && ! grep -qF 'p.b[1]' '$tmp/log'"
check 'nothing staged is left behind' "[ -z \"\$(ls -A '$repo/workOutput' | grep samplePoints)\" ]"

echo 'resubmitting'
submit --samplePointsFile pts.csv -s spTest
check 'the same csv again is accepted' "[ $? -eq 0 ]"
check 'without -n nothing is noted about it' "! grep -q -e 'Note: -n' -e 'numSample' '$tmp/log'"
LC_ALL=C submit --samplePointsFile pts.csv -s spTest
check 'also from a session with another locale' "[ $? -eq 0 ]"
sed -i 's/^B:1,3,4$/B:1,3,5/' "$repo/pts.csv"
submit --samplePointsFile pts.csv -s spTest
check 'a changed csv under the same name stops' "[ $? -ne 0 ] && grep -q 'differ' '$tmp/log'"
check 'naming the file that differs and the output folder to remove' \
	"grep -q 'suppliedSamplePoints.RDS' '$tmp/log' && grep -q 'remove workOutput/$expID ' '$tmp/log'"
outOld="$repo/workOutput/spOld-S2-policy_EMB-ClimateFeedback_On-ClimateSTAOverride_Off"
mkdir -p "$outOld/detectedParmSpace"
touch "$outOld/detectedParmSpace/workUnit-1.RDS"
submit --samplePointsFile ptsNoCase.csv -s spOld
check 'an output folder with runs of other points stops' "[ $? -ne 0 ] && grep -q 'other sample points' '$tmp/log'"

echo 'a csv without Case'
submit --samplePointsFile ptsNoCase.csv -s spNoCase
check 'the submit succeeds' "[ $? -eq 0 ]"
outNoCase="$repo/workOutput/spNoCase-S2-policy_EMB-ClimateFeedback_On-ClimateSTAOverride_Off"
check 'the points are there' "[ -f '$outNoCase/suppliedSamplePoints.RDS' ]"
check 'without labels' "[ ! -e '$outNoCase/runCases.csv.gz' ]"

echo 'a csv with Run, as written by python'
printf 'Run,p.a[1],p.b[1]\n0,1,2\n1,3,4\n' > "$repo/ptsRun.csv"
submit --samplePointsFile ptsRun.csv -s spRun
check 'the submit succeeds' "[ $? -eq 0 ]"
outRun="$repo/workOutput/spRun-S2-policy_EMB-ClimateFeedback_On-ClimateSTAOverride_Off"
check 'the Run labels are the Case of each run' \
	"[ \"\$(zcat '$outRun/runCases.csv.gz' 2>/dev/null | tr '\n' ' ')\" = 'id,Case 1,0 2,1 ' ]"

echo 'options the csv replaces'
submit --samplePointsFile ptsNoCase.csv -s spConflict --infoFile x.csv
check '--infoFile stops' "[ $? -ne 0 ] && grep -q 'samplePointsFile' '$tmp/log'"
submit --samplePointsFile ptsNoCase.csv -s spConflict --cpsp true
check '--cpsp true stops' "[ $? -ne 0 ] && grep -q 'samplePointsFile' '$tmp/log'"
grep -v '^name.samplePointsFile <-' "$repo/config.R" > "$repo/olderConfig.R"
submit --samplePointsFile ptsNoCase.csv -s spOlderConfig --conf olderConfig.R
check 'a config template without name.samplePointsFile stops' \
	"[ $? -ne 0 ] && grep -q 'name.samplePointsFile' '$tmp/log'"

echo 'a config template that sets name.frida_info itself'
sed "s|^# name.frida_info <-.*|&\nname.frida_info <- 'someOther.csv'|" "$repo/config.R" > "$repo/infoSetConfig.R"
submit --samplePointsFile ptsNoCase.csv -s spInfoSet --conf infoSetConfig.R
infoSetConfig="$repo/spInfoSet-S2-policy_EMB-ClimateFeedback_On-ClimateSTAOverride_Off_config.R"
check 'the submit succeeds' "[ $? -eq 0 ]"
check 'the template'\''s own name.frida_info is gone' "! grep -q \"^name.frida_info <- 'someOther.csv'\" '$infoSetConfig'"
check 'the frida_info of the points is the only one set' \
	"[ \$(grep -c '^name.frida_info <-' '$infoSetConfig') -eq 1 ] && grep -q '^name.frida_info <- .spInfoSet-S2.*-samplePointsParms.csv' '$infoSetConfig'"

echo 'a model without Parameter Info.csv'
submit --samplePointsFile ptsNoCase.csv -s spPreV3 --frida fixtureModelPreV3
check 'the submit succeeds' "[ $? -eq 0 ]"
check 'with the model values of frida_info_preV3.csv' \
	"grep -q '\"p.a\\[1\\]\",1.5,' '$repo/FRIDA-info/spPreV3-S2-policy_EMB-ClimateFeedback_On-ClimateSTAOverride_Off-samplePointsParms.csv'"

echo 'copySamplePoints set in the input section'
sed -i 's/^copySamplePoints=.*/copySamplePoints="true"/' "$repo/submit_UncertaintyAnalysisLevante.sh"
submit --samplePointsFile ptsNoCase.csv -s spInputCopy
check 'the supplied points take its place' "[ $? -eq 0 ] && grep -q 'not copying' '$tmp/log'"
check 'and nothing is copied' "[ -f '$repo/workOutput/spInputCopy-S2-policy_EMB-ClimateFeedback_On-ClimateSTAOverride_Off/suppliedSamplePoints.RDS' ]"
submit --samplePointsFile ptsNoCase.csv -s spInputCopy --cpsp true
check 'given on the command line it still stops' "[ $? -ne 0 ] && grep -q 'samplePointsFile' '$tmp/log'"

echo
echo "$ok ok, $fail failed"
if [ $fail -gt 0 ]; then
	echo 'output of the submits, without the package loading:'
	grep -v -e '^Loading' -e '^Attaching' -e '^The following' -e '^    ' "$tmp/allLogs"
	exit 1
fi
