#!/bin/bash

cd -- "$(dirname -- "$0")" || exit 1
submissionFile=myCondor_seed.job
dataset="${1:-run3pp}"
seedListDir="seed_list_${dataset}_ana591"

if [[ "$dataset" != run3pp || $# -gt 2 ]]; then
  echo "Usage: $0 [run3pp [RUN]]" >&2
  exit 2
fi

runs="79510 79511 79512 79513 79514 79515 79516 79527 79528 79529 79530 79564 79566 79567 79569 79571 79572 79596 79597 79600 79627 79653 79656 79658 79659 79709 79711 79732 79733 79828 79853 79854 79855 79857 79858 79859 79877 79880 79900 79902 79908 79910 79939 79940 79941 79943 79992 80009 80011 80014 80015 80858 80859 80864 80866 80878 80879 80880 80891 80892 80893 80895 80901 80902 80904 80905 80906 80908 80909 80915 81556 81558 81566 81575 81577 81580 81581 81583 81584 81585 81586 81600 81601 81609"
if (( $# == 2 )); then
  [[ "$2" =~ ^[0-9]+$ && " $runs " == *" $2 "* ]] || exit 2
  runs="$2"
fi

optionsFile=$(mktemp) || exit 1
trap 'rm -f -- "$optionsFile"' EXIT

for run in $runs
do
  : > "$optionsFile" || exit 1
  for seedList in "${seedListDir}/${run}"/"${dataset}"-*-calo-*.list
  do
    [ -f "$seedList" ] || continue
    printf '0 %s/%s 0\n' "$PWD" "$seedList" >> "$optionsFile" || exit 1
  done

  if [ -s "$optionsFile" ]; then
    echo "Submitting run ${run}"
    condor_submit "optionsFile=$optionsFile" "$submissionFile" || exit 1
  else
    echo "No Seed lists for run ${run}" >&2
  fi
done
