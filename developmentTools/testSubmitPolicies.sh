#!/bin/bash
# testSubmitPolicies.sh ####
#
# submit_UncertaintyAnalysisLevante.sh --pol takes several policy files, as names
# in FRIDA-configs/ or as paths to them, e.g. FRIDA-configs/policy_BCP_*.csv
# expanded by the shell, and submits one run per file.
#
# Runs in a copy of the repository with a stand-in model, stella and sbatch, as
# the submit script writes its scripts into the repository and runs the model.
#
# Run from the repository root:
#   bash developmentTools/testSubmitPolicies.sh

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
repo="$tmp/repo"
mkdir -p "$repo" "$tmp/bin"
git ls-files -z --cached --others --exclude-standard | tar --null -T - -cf - | tar -C "$repo" -xf -

mkdir -p "$repo/fixtureModel" "$repo/workOutput"
echo 'a model' > "$repo/fixtureModel/FRIDA.stmx"
mkdir -p "$repo/Stella_Simulator_Linux"
printf '#!/bin/sh\nexit 0\n' > "$repo/Stella_Simulator_Linux/stella_simulator"
chmod +x "$repo/Stella_Simulator_Linux/stella_simulator"
echo 'invisible(TRUE)' > "$repo/initialise.R"
for p in A B C; do
	echo 'a policy' > "$repo/FRIDA-configs/policy_tst$p.csv"
done
mkdir -p "$repo/elsewhere"
echo 'a policy' > "$repo/elsewhere/policy_tstOut.csv"
# logs the runscript, fails for runs whose name holds $failPolicy
cat > "$tmp/bin/sbatch" <<EOF
#!/bin/sh
echo "\$1" >> "$tmp/sbatchCalls"
case "\$1" in *"\${failPolicy:-none}"*) exit 1;; esac
echo Submitted batch job 1
EOF
chmod +x "$tmp/bin/sbatch"
export PATH="$tmp/bin:$PATH"

ok=0
fail=0
check(){
	if eval "$2"; then echo "  ok   $1"; ok=$((ok+1)); else echo "  FAIL $1"; fail=$((fail+1)); fi
}
submit(){
	: > "$tmp/sbatchCalls"
	(cd "$repo" && ./submit_UncertaintyAnalysisLevante.sh --frida fixtureModel --plt false --drs false "$@") > "$tmp/log" 2>&1
	local status=$?
	{ echo "=== submit $*"; cat "$tmp/log"; } >> "$tmp/allLogs"
	return $status
}
expID(){ echo "$1-S10000-policy_tst$2-ClimateFeedback_On-ClimateSTAOverride_Off"; }
submitted(){ grep -qx "$(expID "$1" "$2").run" "$tmp/sbatchCalls" && [ -f "$repo/workOutput/$(expID "$1" "$2")/status" ]; }
calls(){ wc -l < "$tmp/sbatchCalls"; }

echo 'paths expanded by the shell from a wildcard'
submit --pol $(cd "$repo" && echo FRIDA-configs/policy_tst*.csv) -s glob
check 'the submit succeeds' "[ $? -eq 0 ]"
check 'one run per policy' "[ \$(calls) -eq 3 ] && submitted glob A && submitted glob B && submitted glob C"
check 'no folder from the path in the expID' "[ ! -e '$repo/workOutput/glob-S10000-FRIDA-configs' ]"
check 'the runs are announced' "grep -q 'Submitting 3 policy runs' '$tmp/log'"
check 'each run is named' "grep -q 'run 1 of 3: policy_tstA.csv' '$tmp/log' && grep -q 'run 3 of 3: policy_tstC.csv' '$tmp/log'"
check 'and summed up' "grep -q 'Submitted 3 of 3 policy runs' '$tmp/log'"

echo 'a list of names followed by another option'
submit --pol policy_tstA.csv policy_tstC.csv -s list
check 'the submit succeeds' "[ $? -eq 0 ]"
check 'one run per name, with the option after the list' \
	"[ \$(calls) -eq 2 ] && submitted list A && submitted list C"

echo 'the same policy twice'
submit --pol policy_tstA.csv FRIDA-configs/policy_tstA.csv -s twice
check 'is submitted once' "[ $? -eq 0 ] && [ \$(calls) -eq 1 ] && submitted twice A"

echo 'a list in the input section'
cp "$repo/submit_UncertaintyAnalysisLevante.sh" "$tmp/submit.orig"
sed -i "0,/^policyFile=/s/^policyFile=.*/policyFile='policy_tstA.csv policy_tstB.csv'/" "$repo/submit_UncertaintyAnalysisLevante.sh"
submit -s input
check 'the submit succeeds' "[ $? -eq 0 ]"
check 'one run per name' "[ \$(calls) -eq 2 ] && submitted input A && submitted input B"
cp "$tmp/submit.orig" "$repo/submit_UncertaintyAnalysisLevante.sh"

echo 'one of the runs fails'
failPolicy=policy_tstB submit --pol policy_tstA.csv policy_tstB.csv policy_tstC.csv -s failing
check 'the submit fails' "[ $? -ne 0 ]"
check 'the others are still submitted' "[ \$(calls) -eq 3 ] && submitted failing A && submitted failing C"
check 'the summary names the failed one' \
	"grep -q 'Submitted 2 of 3 policy runs' '$tmp/log' && grep -q 'Failed: policy_tstB.csv' '$tmp/log'"

echo 'a policy outside FRIDA-configs/'
submit --pol policy_tstA.csv elsewhere/policy_tstOut.csv -s outside
check 'stops' "[ $? -ne 0 ] && grep -q \"'elsewhere/policy_tstOut.csv' is not a policy file in FRIDA-configs/\" '$tmp/log'"
check 'before anything is submitted' "[ \$(calls) -eq 0 ]"

echo 'a wildcard that matches nothing'
submit --pol 'FRIDA-configs/policy_none*.csv' -s none
check 'stops' "[ $? -ne 0 ] && grep -q 'policy_none\\*.csv' '$tmp/log' && [ \$(calls) -eq 0 ]"

echo 'a single policy'
submit --pol FRIDA-configs/policy_tstA.csv -s onePath
check 'as a path is submitted' "[ $? -eq 0 ] && [ \$(calls) -eq 1 ] && submitted onePath A"
check 'without the messages for several' "! grep -q 'policy runs' '$tmp/log'"
submit --pol policy_tstB.csv -s oneName
check 'as a name is submitted' "[ $? -eq 0 ] && [ \$(calls) -eq 1 ] && submitted oneName B"
check 'without the messages for several' "! grep -q 'policy runs' '$tmp/log'"

echo
echo "$ok ok, $fail failed"
if [ $fail -gt 0 ]; then
	echo 'output of the submits, without the package loading:'
	grep -v -e '^Loading' -e '^Attaching' -e '^The following' -e '^    ' "$tmp/allLogs"
	exit 1
fi
