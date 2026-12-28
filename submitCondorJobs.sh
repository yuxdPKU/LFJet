#!/bin/bash

cd -- "$(dirname -- "$0")" || exit 1
submissionFile=myCondor.job
dataset="${1:-run3pp}"
trackListDir="track_list_${dataset}"
seedListDir="seed_list_${dataset}"

case "$dataset" in
  run3pp)
    trackListDir="track_list_run3pp_ana591"
    seedListDir="seed_list_run3pp_ana591"
    runs=""
    for runDir in "$trackListDir"/[0-9]*; do
      run=${runDir##*/}
      [[ -d "$runDir" && "$run" =~ ^[0-9]+$ ]] || continue
      [[ -d "$seedListDir/$run" ]] || { echo "Missing Seed directory for run $run" >&2; exit 1; }
      runs="$runs $run"
    done
    [[ -n "$runs" ]] || { echo "No ana591 runs in $trackListDir" >&2; exit 1; }
    ;;
  run3oo)
    runs="82653 82673 82680 82685 82687 82689 82699 82701 82703 82672 82674 82684 82686 82688 82690 82700 82702"
    ;;
  *)
    echo "Usage: $0 [run3pp|run3oo]" >&2
    exit 2
    ;;
esac

if [[ -n "$2" ]]; then
  [[ "$2" =~ ^[0-9]+$ && " $runs " == *" $2 "* ]] || exit 2
  runs="$2"
fi

optionsFile=$(mktemp "$PWD/log/track-options.XXXXXXXX") || exit 1
trap 'rm -f -- "$optionsFile"' EXIT

for run in $runs
do
  : > "$optionsFile" || exit 1
  for trackList in "${trackListDir}/${run}"/"${dataset}"-*-calo-*.list
  do
    [ -f "$trackList" ] || continue
    seedList="${seedListDir}/${run}/${trackList##*/}"
    if [ ! -f "$seedList" ]; then
      echo "File ${seedList} is missing" >&2
      exit 1
    fi
    printf '0 %s/%s %s/%s 0\n' "$PWD" "$trackList" "$PWD" "$seedList" >> "$optionsFile" || exit 1
  done

  if [ -s "$optionsFile" ]; then
    echo "Submitting run ${run}"
    condor_submit "optionsFile=$optionsFile" "$submissionFile" || exit 1
  else
    echo "No paired Track/Seed lists for run ${run}" >&2
  fi
done
