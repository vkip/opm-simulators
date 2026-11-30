#!/usr/bin/env bash
set -euo pipefail

# A USEFLUX sector whose parent had no temperature: cold water injected in the
# sector flows out across its I+ face for 150 days, cooling the rock beyond,
# and then comes back for 150 days. The truth is the same parent run thermal.
#
# From a FLUX file without temperatures, the exterior can be held at the
# initial temperature, given by conduction-only heat-loss columns, or by
# columns that the fluid crossing the face flows through as well
# (--heat-loss-column-advection). Only those bring the cold water back: the
# others return it at the initial temperature, or near it, and leave the
# sector's boundary cells tens of degrees too warm after the reversal.
#
# With TEMP as the last argument, the sector and the truth run with the
# sequential temperature model instead of THERMAL.

flow_bin="$1"
flow_isothermal_bin="$2"
summary_bin="$3"
parent_deck="$4"
sector_deck="$5"

if [[ "${6:-}" == "TEMP" ]]; then
    mkdir -p temp_decks
    for name in parent_deck sector_deck; do
        deck="${!name}"
        sed 's/^THERMAL$/TEMP/' "$deck" > "temp_decks/$(basename "$deck")"
        printf -v "$name" '%s' "$(pwd)/temp_decks/$(basename "$deck")"
    done
fi

parent_base="$(basename "$parent_deck" .DATA)"
sector_base="$(basename "$sector_deck" .DATA)"
steps=(--solver-max-time-step-in-days=5)

# run <dir> <flow> <deck> <FLUX file or ""> [flow options...]
run() {
    local dir="$1" bin="$2" deck="$3" flux="$4"
    shift 4
    rm -rf "$dir"
    mkdir -p "$dir"
    cp "$deck" "$dir/"
    if [[ -n "$flux" ]]; then
        cp "$flux" "$dir/${parent_base}.FLUX"
    fi
    (cd "$dir" && "$bin" "$(basename "$deck")" --output-dir=. "${steps[@]}" "$@" > run.log 2>&1) || {
        echo "check-heat-loss-advection: the run in ${dir} failed" >&2
        tail -20 "${dir}/run.log" >&2
        exit 1
    }
}

run truth "$flow_bin" "$parent_deck" ""
mkdir -p isothermal
sed '/^THERMAL$/d; /^TEMP$/d' "$parent_deck" > "isothermal/${parent_base}.DATA"
run isothermal_parent "$flow_isothermal_bin" "isothermal/${parent_base}.DATA" ""
grep -q "FLXTEMP" "isothermal_parent/${parent_base}.FLUX" && {
    echo "check-heat-loss-advection: the isothermal parent wrote temperatures" >&2
    exit 1
}

flux="isothermal_parent/${parent_base}.FLUX"
run initial "$flow_bin" "$sector_deck" "$flux" --flux-boundary-temperature=initial
run column "$flow_bin" "$sector_deck" "$flux" --flux-boundary-temperature=column
run advection "$flow_bin" "$sector_deck" "$flux" --flux-boundary-temperature=column \
    --heat-loss-column-advection=true
grep -q "carried by the fluid flowing through them" "advection/${sector_base}.PRT" || {
    echo "check-heat-loss-advection: no fluid flowed through the columns" >&2
    exit 1
}

keys="BTEMP:10,1,2 BTEMP:9,1,2 BTEMP:7,1,2"
days="60 120 150 165 180 210 240 270 300"

# The block temperatures at the chosen days, one line per day.
temps_at() {
    # shellcheck disable=SC2086
    "$summary_bin" "$1.SMSPEC" TIME $keys 2>/dev/null \
        | awk -v days="$days" 'BEGIN { n = split(days, d, " "); for (i = 1; i <= n; ++i) want[d[i]] = 1 }
                               $1 ~ /^[0-9.]+$/ && (($1 + 0) in want) { print }'
}

truth="$(temps_at "truth/${parent_base}")"

# Largest temperature difference from the truth, or -1 when the runs do not
# both report every chosen day.
worst() {
    local ndays
    ndays="$(echo "$days" | wc -w)"
    paste -d ' ' <(echo "$truth") <(temps_at "$1") \
        | awk -v n="$ndays" 'BEGIN { w = -1 } NF != 8 || $1 != $5 { w = -1; bad = 1; exit }
                             { for (c = 2; c <= 4; ++c) { d = $c - $(c + 4); if (d < 0) d = -d; if (d > w) w = d } }
                             END { print (!bad && NR == n) ? w : -1 }'
}

initial_worst="$(worst "initial/${sector_base}")"
column_worst="$(worst "column/${sector_base}")"
advection_worst="$(worst "advection/${sector_base}")"
echo "check-heat-loss-advection: sector off the thermal parent by ${initial_worst} C (initial)," \
     "${column_worst} C (column), ${advection_worst} C (column with advection)"

awk -v got="$column_worst" 'BEGIN { exit !(got > 20.0) }' || {
    echo "check-heat-loss-advection: with conduction-only columns the sector is only ${column_worst} C" \
         "off, too little for the test to mean anything" >&2
    exit 1
}
awk -v got="$advection_worst" 'BEGIN { exit !(got >= 0 && got < 4.0) }' || {
    echo "check-heat-loss-advection: with advection the sector is up to ${advection_worst} C off the" \
         "thermal parent, expected below 4" >&2
    exit 1
}
