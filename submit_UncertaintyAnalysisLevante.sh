#!/bin/bash

##############################################################################
########                  Change input here                           ########
##############################################################################
# If you want to change other things, these need to be changed in the
# respective .R files directly! Or, ideally, add the option to change them also
# here in the script. Any change to e.g. config.R or runMLEandParmSpace.R will
# always be used in the future, as these are the templates for this script!

numWorkers=250
numSample=10000
chunkSizePerWorker=100
likeCutoffRatio=1000

#### experiment id custom addition
# experiment id at bottom of input section to include policy name by default
expIDPreString='UA'

### SLURM settings
# How long will it take approximately? Job will be killed after this time!
# But max 8:00 hours and the shorter the run is, the earlier the job gets run
hours=2
minutes=00

# Does the job need larger memory?
# (the larger the memory you request, the longer the job might sit in the queue, if the machine is full)
memorySize='256G' # can be ['256G' '512G', '1024G'], '256G' sometimes fails with 100,000 samples


# Use a different group account for ressources? Which partition?
account=REPLACE_ME 
partition=compute

# Enter Email here in case you want to receive a mail, when the job failed
email=REPLACE_ME

# Copy ranges from pre-existing work?
# This should be the name of workOutput from which the files will be copied!
copyID='UA_EMB_nS100000'
# What to copy?
copyParmRangesAndScales="false"
copySamplePoints="false" # for run-by-run comparisons

# Which baseline configuration file to use as the template
configFile=config.R

# where to store outputs
baseOutputDir=workOutput

outputType='csv' # can be 'both', 'csv' or 'RDS' . 'RDS' and 'both' use much more 
# memory. Pure csv can be concatenated on disk without having to load the whole file.
# csv will be gzipped based on the config setting in the main config file.
plotting='true' # avoiding the plotting can save quit some compute time
detRepSample='true' # needed for the plots that show the representative subsample
#and for generating the rep sample
forceParBounds=F
symmetricRanges=Min

#### OPTIONAL: USING DIFFERENT INPUT FILES?
# FRIDA folder
FRIDA='FRIDAforUncertaintyAnalysis'

# These need to be located in the FRIDA-configs/ folder!
# policyFile can list several files separated by spaces, or a wildcard, one run each
policyFile='policy_EMB.csv'
climateFeedbackFile='ClimateFeedback_On.csv'
climateSTAOverrideFile='ClimateSTAOverride_Off.csv'
climateSTAOverrideFileTS='ClimateSTAOverrideTS_none.csv'
baselineParmFile=''

# csv of sample points to run instead of a sobol sequence, path from this folder.
# Its row count sets numSample, and a frida_info file of its parameters is made
# in FRIDA-info/ and used as infoFile and externalRangesFile. Only its parameters
# are varied, integerParmsFile is not used.
samplePointsFile=''

# These need to be located in the FRIDA-info/ folder!
# infoFile only needs to be set to override the automatic choice in config.R,
# which uses the Parameter Info.csv distributed with FRIDA if it is present and
# falls back to frida_info_preV3.csv for older versions of the model.
infoFile=''
integerParmsFile='frida_integer_parms.csv'
externalRangesFile='frida_external_ranges.csv'
excludeParmFile='frida_parameter_exclusion_list.csv'
excludeVarFile='frida_variable_exclusion_list.csv'
extraExportFile='frida_extra_variables_to_export_list.csv'

##############################################################################
########                 End of input section                      ###########
##############################################################################

##############################################################################
########            Overrides from command line                    ###########
##############################################################################
function usage(){
  cat <<EOF
Usage: $0 [option value]...
Prepares and submits an uncertainty analysis job. Values in brackets are the
ones currently set.

  -s, --expIDPreString VAL                   experiment id prefix [${expIDPreString}]
  -w, --numWorkers N                         parallel workers [${numWorkers}]
  -n, --numSample N                          samples [${numSample}]
  -k, --chunkSizePerWorker N                 samples per worker chunk [${chunkSizePerWorker}]
      --lcr, --likeCutoffRatio N             likelihood cutoff ratio [${likeCutoffRatio}]
  -h, --hours N                              SLURM time limit, hours [${hours}]
  -m, --minutes N                            SLURM time limit, minutes [${minutes}]
  -M, --memorySize VAL                       node memory, 256G, 512G or 1024G [${memorySize}]
  -a, --account VAL                          SLURM account [${account}]
  -p, --partition VAL                        SLURM partition [${partition}]
  -e, --email VAL                            mail address for job notifications [${email}]
  -c, --cid, --copyID VAL                    output folder to copy ranges and samples from [${copyID}]
      --cpps, --copyParmRangesAndScales VAL  copy parameter ranges and scales, true/false [${copyParmRangesAndScales}]
      --cpsp, --copySamplePoints VAL         copy sample points, true/false [${copySamplePoints}]
      --frida, --FRIDA DIR                   FRIDA model folder [${FRIDA}]
      --pol, --policyFile FILE...            policies, names in FRIDA-configs/ or paths to them,
                                             e.g. FRIDA-configs/policy_BCP_*.csv, one run each [${policyFile}]
      --cfb, --climateFeedbackFile FILE      climate feedback switches, in FRIDA-configs/ [${climateFeedbackFile}]
      --sta, --climateSTAOverrideFile FILE   STA override, in FRIDA-configs/ [${climateSTAOverrideFile}]
      --stats, --climateSTAOverrideFileTS FILE  STA override time series, in FRIDA-configs/ [${climateSTAOverrideFileTS}]
      --blp, --baselineParmFile FILE         baseline parameters, in FRIDA-configs/ [${baselineParmFile}]
      --samplePointsFile FILE                csv of sample points to run, nothing else is varied;
                                             sets -n, --infoFile and --externalRangesFile, uses no
                                             integer parms [${samplePointsFile}]
      --infoFile FILE                        parameter info, in FRIDA-info/, empty for automatic [${infoFile}]
      --integerParmsFile FILE                integer parameter list, in FRIDA-info/ [${integerParmsFile}]
      --externalRangesFile FILE              fixed parameter ranges, in FRIDA-info/ [${externalRangesFile}]
      --excludeParmFile FILE                 parameter exclusion list, in FRIDA-info/ [${excludeParmFile}]
      --extraExportFile FILE                 extra variables to export, in FRIDA-info/ [${extraExportFile}]
      --conf, --configFile FILE              config template [${configFile}]
      --baseOutputDir DIR                    output folder [${baseOutputDir}]
      --outputType VAL                       csv, RDS or both [${outputType}]
      --plt, --plotting VAL                  plot all runs, true/false [${plotting}]
      --drs, --detRepSample VAL              determine representative samples, true/false [${detRepSample}]
      --frb, --forceParBounds VAL            force parameter bounds, T/F [${forceParBounds}]
      --sym, --symmetricRanges VAL           symmetric ranges [${symmetricRanges}]
      --help                                 show this help
EOF
}

# options a samplePointsFile sets itself, when given on the command line
replacedBySamplePoints=''
# the runs of several policies are submitted with these
args=("$@")
while [ $# -gt 0 ]; do
  case "$1" in
    --help)
      usage
      exit 0
      ;;
    -s|--expIDPreString)
      expIDPreString="$2"
      ;;
    -w|--numWorkers)
      numWorkers="$2"
      ;;
    -n|--numSample)
      numSample="$2"
      numSampleGiven="$2"
      ;;
    -k|--chunkSizePerWorker)
      chunkSizePerWorker="$2"
      ;;
    -h|--hours)
      hours="$2"
      ;;
    -m|--minutes)
      minutes="$2"
      ;;
    -M|--memorySize)
      memorySize="$2"
      ;;
    -a|--account)
      account="$2"
      ;;
    -p|--partition)
      partition="$2"
      ;;
    -e|--email)
      email="$2"
      ;;
    -c|--cid|--copyID)
      copyID="$2"
      ;;
    --cpps|--copyParmRangesAndScales)
      copyParmRangesAndScales="$2"
      ;;
    --cpsp|--copySamplePoints)
      copySamplePoints="$2"
      copySamplePointsGiven="$2"
      ;;
    --frida|--FRIDA)
      FRIDA="$2"
      ;;
    --infoFile)
      infoFile="$2"
      replacedBySamplePoints="${replacedBySamplePoints} $1"
      ;;
    --integerParmsFile)
      integerParmsFile="$2"
      replacedBySamplePoints="${replacedBySamplePoints} $1"
      ;;
    --externalRangesFile)
      externalRangesFile="$2"
      replacedBySamplePoints="${replacedBySamplePoints} $1"
      ;;
    --samplePointsFile)
      samplePointsFile="$2"
      ;;
    --excludeParmFile)
    	excludeParmFile="$2"
      ;;
    --pol|--policyFile)
      # every value up to the next option
      policies=()
      policiesGiven=true
      while [ $# -gt 1 ] && [ "${2#-}" = "$2" ]; do
        policies+=("$2")
        shift
      done
      shift
      continue
      ;;
    --cfb|--climateFeedbackFile)
      climateFeedbackFile="$2"
      ;;
    --sta|--climateSTAOverrideFile)
      climateSTAOverrideFile="$2"
      ;;
    --stats|--climateSTAOverrideFileTS)
      climateSTAOverrideFileTS="$2"
      ;;
    --blp|--baselineParmFile)
      baselineParmFile="$2"
      ;;
    --plt|--plotting)
    	plotting="$2"
    	;;
    --drs|--detRepSample)
    	detRepSample="$2"
    	;;
  	--lcr|--likeCutoffRatio)
  		likeCutoffRatio="$2"
  		;;
    --baseOutputDir)
      baseOutputDir="$2"
      ;;
    --outputType)
      outputType="$2"
      ;;
    --extraExportFile)
    	extraExportFile="$2"
    	;;
    --frb|--forceParBounds)
      forceParBounds="$2"
      ;;
    --sym|--symmetricRanges)
      symmetricRanges="$2"
      ;;
    --conf|--configFile)
    	configFile="$2"
    	;;
    *)
      printf "Error: Invalid argument: $1, see --help\n"
      exit 1
  esac
  shift
  shift
done

#############################################################################
########              One run per policy file                      ##########
#############################################################################

if [ -z "${policiesGiven}" ]; then
  # unquoted, to split a list and expand a wildcard
  policies=( ${policyFile} )
fi
policyNames=()
for p in "${policies[@]}"; do
  [ -z "${p}" ] && continue
  name="${p##*/}"
  if [ ! -f "FRIDA-configs/${name}" ] || { [ "${name}" != "${p}" ] && [ ! "${p}" -ef "FRIDA-configs/${name}" ]; }; then
    echo "Error: '${p}' is not a policy file in FRIDA-configs/"
    exit 1
  fi
  case " ${policyNames[*]} " in
    *" ${name} "*) ;;
    *) policyNames+=("${name}");;
  esac
done

if [ ${#policyNames[@]} -gt 1 ]; then
  echo "Submitting ${#policyNames[@]} policy runs:"
  printf '  %s\n' "${policyNames[@]}"
  failed=()
  for i in "${!policyNames[@]}"; do
    echo "=== Policy run $((i+1)) of ${#policyNames[@]}: ${policyNames[i]}"
    bash "$0" "${args[@]}" --pol "${policyNames[i]}" || failed+=("${policyNames[i]}")
  done
  echo "Submitted $(( ${#policyNames[@]} - ${#failed[@]} )) of ${#policyNames[@]} policy runs"
  if [ ${#failed[@]} -gt 0 ]; then
    echo "Failed: ${failed[*]}"
    exit 1
  fi
  exit 0
fi
policyFile="${policyNames[0]}"

#############################################################################
########              Validate input files                         ##########
#############################################################################

if [ -n "${samplePointsFile}" ]; then
  if [ -n "${replacedBySamplePoints}" ]; then
    echo "Error: --samplePointsFile can not be combined with${replacedBySamplePoints}: it makes the info file and ranges from the csv and varies no integer parms"
    exit 1
  fi
  if [ "${copySamplePointsGiven}" = "true" ]; then
    echo "Error: --samplePointsFile and --cpsp true both supply the sample points, use one"
    exit 1
  fi
  if [ "${copySamplePoints}" = "true" ]; then
    echo "Note: not copying the sample points of ${copyID} as copySamplePoints in the input section says, they come from ${samplePointsFile}"
    copySamplePoints="false"
  fi
  if [ ! -f "${samplePointsFile}" ]; then
    echo "Error: samplePointsFile '${samplePointsFile}' not found"
    exit 1
  fi
fi

# Config template (working directory)
if [ ! -f "${configFile}" ]; then
  echo "Error: configFile '${configFile}' not found in working directory"
  exit 1
fi

# FRIDA-configs/ files
for f in "${climateFeedbackFile}" "${climateSTAOverrideFile}" "${climateSTAOverrideFileTS}"; do
  if [ ! -f "FRIDA-configs/${f}" ]; then
    echo "Error: '${f}' not found in FRIDA-configs/"
    exit 1
  fi
done

if [ -n "${policyFile}" ] && [ ! -f "FRIDA-configs/${policyFile}" ]; then
  echo "Error: policyFile '${policyFile}' not found in FRIDA-configs/"
  exit 1
fi

if [ -n "${baselineParmFile}" ] && [ ! -f "FRIDA-configs/${baselineParmFile}" ]; then
  echo "Error: baselineParmFile '${baselineParmFile}' not found in FRIDA-configs/"
  exit 1
fi

# FRIDA-info/ files
# infoFile is optional, config.R picks one itself if it is not given
if [ -n "${infoFile}" ] && [ ! -f "FRIDA-info/${infoFile}" ]; then
  echo "Error: infoFile '${infoFile}' not found in FRIDA-info/"
  exit 1
fi

for f in "${integerParmsFile}" "${externalRangesFile}" "${excludeParmFile}" "${excludeVarFile}" "${extraExportFile}"; do
  if [ ! -f "FRIDA-info/${f}" ]; then
    echo "Error: '${f}' not found in FRIDA-info/"
    exit 1
  fi
done

# R packages
Rmodule=$(grep -m1 '^module load' UncertaintyAnalysis.run)
if [ -n "${Rmodule}" ] && command -v module >/dev/null 2>&1; then
  ${Rmodule}
fi
if ! Rscript -e "source('initialise.R')"; then
  echo "Error: required R packages are missing, see above"
  exit 1
fi

# stella simulator, e.g. an expired license only shows when a model is run
if [ ! -f "${FRIDA}/FRIDA.stmx" ]; then
  echo "Error: '${FRIDA}/FRIDA.stmx' not found"
  exit 1
fi
if ! stellaOut=$(Stella_Simulator_Linux/stella_simulator -i -x -q "${FRIDA}/FRIDA.stmx" 2>&1); then
  echo "${stellaOut}"
  echo "Error: stella simulator failed to run ${FRIDA}/FRIDA.stmx, see above"
  exit 1
fi

# supplied sample points, staged until the expID they give is known
if [ -n "${samplePointsFile}" ]; then
  staging="${baseOutputDir}/.samplePoints-$$"
  trap 'rm -rf "${staging}"' EXIT
  # the model values come from where config.R takes the parameter info from
  parameterInfo="${FRIDA}/Parameter Info.csv"
  if [ ! -f "${parameterInfo}" ]; then
    parameterInfo='FRIDA-info/frida_info_preV3.csv'
  fi
  if ! prepOut=$(Rscript runPrepareSamplePoints.R "${samplePointsFile}" "${parameterInfo}" "${staging}"); then
    echo "${prepOut}"
    echo "Error: the sample points in ${samplePointsFile} can not be used, see above"
    exit 1
  fi
  echo "${prepOut}" | sed '$d'
  fileNumSample=$(echo "${prepOut}" | tail -1 | sed -n 's/^numSample=//p')
  if [ -n "${numSampleGiven}" ]; then
    echo "Note: -n ${numSampleGiven} ignored, the ${fileNumSample} rows of ${samplePointsFile} are the runs"
  fi
  numSample=${fileNumSample}
fi

expID=${expIDPreString}-S${numSample}-${policyFile%.*}-${climateFeedbackFile%.*}-${climateSTAOverrideFile%.*}
if [ -n "${baselineParmFile%.*}" ]; then
	expID=${expID}-${baselineParmFile%.*}
fi

# An earlier submit under this expID has to have had the same sample points, a
# resubmission then resumes its run.
if [ -n "${samplePointsFile}" ]; then
  infoFile="${expID}-samplePointsParms.csv"
  externalRangesFile="${infoFile}"
  # true unless the existing file differs from the staged one. RDS files record
  # the locale and R version that wrote them, so their content is compared.
  sameAsBefore(){
    [ -e "$2" ] || return 0
    [ -e "$1" ] || return 1
    case "$1" in
      *.gz) cmp -s <(zcat "$1") <(zcat "$2");;
      *.RDS) Rscript -e 'f <- commandArgs(TRUE); quit(status=!identical(readRDS(f[1]),readRDS(f[2])))' "$1" "$2";;
      *) cmp -s "$1" "$2";;
    esac
  }
  existingDir="${baseOutputDir}/${expID}"
  for f in "suppliedSamplePoints.RDS:${existingDir}/suppliedSamplePoints.RDS" \
           "runCases.csv.gz:${existingDir}/runCases.csv.gz" \
           "samplePointsParms.csv:FRIDA-info/${infoFile}"; do
    if ! sameAsBefore "${staging}/${f%%:*}" "${f#*:}"; then
      echo "Error: ${f#*:} of an earlier submit of ${expID} differs from what ${samplePointsFile} gives, use another -s or remove ${existingDir} and FRIDA-info/${infoFile}"
      exit 1
    fi
  done
  if [ -d "${existingDir}/detectedParmSpace" ] && [ ! -e "${existingDir}/suppliedSamplePoints.RDS" ]; then
    echo "Error: ${existingDir} holds runs of other sample points, use another -s or remove ${existingDir}"
    exit 1
  fi
  mv "${staging}/samplePointsParms.csv" "FRIDA-info/${infoFile}"
fi

#############################################################################
########     Preparing the R-scripts and the runscript             ##########
#############################################################################

########
# Modify the config file according to the settings above
config=${expID}_config.R
cp $configFile $config

sed -i "s/^numWorkers <-.*$/numWorkers <- ${numWorkers}/" $config
sed -i "s/^numSample <-.*$/numSample <- ${numSample}/" $config
sed -i "s/^likeCutoffRatio <-.*$/likeCutoffRatio <- ${likeCutoffRatio}/" $config
sed -i "s/^chunkSizePerWorker <-.*$/chunkSizePerWorker <- ${chunkSizePerWorker}/" $config
sed -i "s/^name.output <-.*$/name.output <- '${expID}'/" $config
sed -i "s/config.R/${config}/g" $config
sed -i "s/FRIDAforUncertaintyAnalysis/${FRIDA}/" $config
# config.R assigns name.frida_info only inside its auto detection branches, so
# there is no top level line to replace. Instead activate the commented out
# override line, which config.R checks for with exists('name.frida_info'), and
# drop any override the template sets itself.
# Without an infoFile the auto detection in config.R is left alone.
if [ -n "${infoFile}" ]; then
	sed -i "/^name.frida_info <-/d" $config
	sed -i "s|^# name.frida_info <-.*$|name.frida_info <- '${infoFile}'|" $config
	if [ "$(grep -c "^name.frida_info <-" $config)" != "1" ]; then
		echo "Error: ${configFile} has no commented out '# name.frida_info <-' line to set the info file with"
		exit 1
	fi
fi
sed -i "s/^name.frida_integer_parms <-.*$/name.frida_integer_parms <- '${integerParmsFile}'/" $config
sed -i "s/^policyFileName <-.*$/policyFileName <- '${policyFile}'/" $config
sed -i "s/^climateFeedbackSpecFile <-.*$/climateFeedbackSpecFile <- '${climateFeedbackFile}'/" $config
sed -i "s/^climateOverrideSpecFile <-.*$/climateOverrideSpecFile <- '${climateSTAOverrideFile}'/" $config
sed -i "s/^climateOverrideSpecFileTS <- .*$/climateOverrideSpecFileTS <- '${climateSTAOverrideFileTS}'/" $config
sed -i "s/^name.baselineParmFile <-.*$/name.baselineParmFile <- '${baselineParmFile}'/" $config
if [ -n "${samplePointsFile}" ]; then
	sed -i "s@^name.samplePointsFile <-.*\$@name.samplePointsFile <- '${samplePointsFile}'@" $config
	# without it the run would sample a sobol sequence instead
	if ! grep -q "^name.samplePointsFile <- '" $config; then
		echo "Error: ${configFile} has no name.samplePointsFile line for the sample points"
		exit 1
	fi
fi
sed -i "s/^name.frida_external_ranges <-.*$/name.frida_external_ranges <- '${externalRangesFile}'/" $config
sed -i "s/^name.frida_parameter_exclusion_list <-.*$/name.frida_parameter_exclusion_list <- '${excludeParmFile}'/" $config
sed -i "s/^name.frida_variable_exclusion_list <-.*$/name.frida_variable_exclusion_list <- '${excludeVarFile}'/" $config
sed -i "s/^name.frida_extra_variables_to_export_list <-.*$/name.frida_extra_variables_to_export_list <- '${extraExportFile}'/" $config
sed -i "s/^forceParBounds <-.*$/forceParBounds <- ${forceParBounds}/" $config
sed -i "s/^symmetricRanges <-.*$/symmetricRanges <- '${symmetricRanges}'/" $config
sed -i "s@'workOutput'@'${baseOutputDir}'@" $config # use @ as field boundaries as the path cotains /

if [ "$outputType" = "csv" ]; then
	sed -i "/^perVarOutputTypes/c\perVarOutputTypes <- c('csv')" $config
elif [ "$outputType" = "RDS" ]; then
	sed -i "/^perVarOutputTypes/c\perVarOutputTypes <- c('RDS')" $config
elif [ "$outputType" = "both" ]; then
	sed -i "/^perVarOutputTypes/c\perVarOutputTypes <- c('RDS','csv')" $config		
else
	echo "Output Type ${OutputType} not defined, exiting"
	exit 1
fi



#########
# Need to also modify the runMLE and runInitData, to avoid the breaks in R 
# that wait for someone to hit enter and to use the updated config

# modify runInitialise
runInit=${expID}_runInitialiseData.R
cp runInitialiseData.R $runInit

# keep the message, drop the waiting: readline would block a batch job forever,
# and deleting the line would take the second line of a call that spans two with it
sed -i "s/^continue <- readline(/cat(/" $runInit

# modify clusterHelp to use correct config
clusterHelp=${expID}_clusterHelp.R
cp clusterHelp.R $clusterHelp

sed -i "s/config.R/${config}/" $clusterHelp

# modify runMLE
runMLE=${expID}_runMLE.R
cp runMLEandParmSpace.R $runMLE

sed -i "s/config.R/${config}/g" $runMLE
sed -i "s/runInitialiseData.R/${runInit}/g" $runMLE
sed -i "s/clusterHelp.R/${clusterHelp}/g" $runMLE
sed -i "s/^continue <- readline(/cat(/" $runMLE

# modify runPlotAllRuns
if [ "${plotting}" = "true" ]; then
	runPlot=${expID}_runPlotAllRuns.R
	cp runPlotAllRuns.R $runPlot
	sed -i "s/config.R/${config}/g" $runPlot
fi

# modify runDetermineRepresentativeSamples
if [ "${detRepSample}" = "true" ]; then
	runDetRepSample=${expID}_runDetermineRepresentativeSamples.R
	cp runDetermineRepresentativeSamples.R $runDetRepSample
	sed -i "s/config.R/${config}/g" $runDetRepSample
	sed -i "s/runInitialiseData.R/${runInit}/g" $runDetRepSample
fi


# Create the runscript from the template
template='UncertaintyAnalysis.run'
runscript="${expID}.run"
#runscript="${expID}_numW=${numWorkers}_numS=${numSample}_maxC=${maxConnections}.run"

cp $template $runscript

# Modify the template
sed -i "s/time=01:00:00/time=0${hours}:${minutes}:00/" $runscript
sed -i "s/account=mh0033/account=${account}/" $runscript
sed -i "s/partition=compute/partition=${partition}/" $runscript
sed -i "s/ntasks-per-node=128/ntasks-per-node=${numWorkers}/" $runscript
sed -i "s/constraint=256G/constraint=${memorySize}/" $runscript
sed -i "s/expID/${expID}/g" $runscript
sed -i "s/jdoe@mail.com/${email}/" $runscript
sed -i "s@workOutput@${baseOutputDir}@" $runscript # use @ as field boundaries as the path cotains /
sed -i "s/config.R/${config}/" $runscript
sed -i "s/runMLEandParmSpace.R/${runMLE}/" $runscript
if [ "${plotting}" = "true" ]; then
	 sed -i "s/runPlotAllRuns.R/${runPlot}/" $runscript
else
	sed -i "s/source('runPlotAllRuns.R'); //" $runscript
fi
if [ "${detRepSample}" = "true" ]; then
	 sed -i "s/runDetermineRepresentativeSamples.R/${runDetRepSample}/" $runscript
else
	sed -i "s/source('runDetermineRepresentativeSamples.R'); //" $runscript
fi

#############################################################################
############ Copying parameter ranges and scales ############################
#############################################################################

expDir="${baseOutputDir}/${expID}"
if [ -d "$expDir" ]; then
	echo $expDir already exists       
else
	mkdir $expDir
fi

if [ -n "${samplePointsFile}" ]; then
	mv "${staging}"/* "${expDir}/"
fi


if [ "$copyParmRangesAndScales" = "true" ]; then
	for filename in 'parscale.RDS' 'sampleParmsParscale.csv' 'sampleParmsParscaleRanged.csv' 'sampleParmsParscaleRanged.RDS' 'sigma-indepParms.RDS' 'sigma.RDS'; do
		file=${baseOutputDir}/${copyID}/${filename}
		if [ -e $file ]; then
			cp ${file}  ${expDir}/
		else
			echo "File ${file} not found, exiting"
			exit 1
		fi
	done
	# without the key the copied ranges are determined again. Runs from before
	# the key have none, and a key left from an earlier run here would not
	# belong to the copied ranges.
	keyFile=${baseOutputDir}/${copyID}/sampleParmsParscaleRanged.key.RDS
	if [ -e $keyFile ]; then
		cp ${keyFile} ${expDir}/
	else
		rm -f ${expDir}/sampleParmsParscaleRanged.key.RDS
	fi
fi


if [ "$copySamplePoints" = "true" ]; then
	for filename in 'samplePoints.RDS'; do
		file=${baseOutputDir}/${copyID}/${filename}
		if [ -e $file ]; then
			cp ${file}  ${expDir}/
		else
			echo "File ${file} not found, exiting"
			exit 1
		fi
	done
fi

#############################################################################
#######                    Submit the Job                            ########
#############################################################################
echo submitted > $expDir/status
echo $runscript
sbatch $runscript

