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
    runs="79529 79564 79566 79567 79569 79571 79572 79992 80009 80015 80858 80859 80864 80866 80878 80879 80880 80891 80892 80893 80895 80901 80902 80904 80905 80906 80908 80909 80915 81556 81558 81566 81575 81577 81580 81581 81583 81584 81585 81586 81600 81601 81609"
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

optionsFile=$(mktemp) || exit 1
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
