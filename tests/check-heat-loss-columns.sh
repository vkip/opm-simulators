#!/usr/bin/env bash
set -euo pipefail

# Heat-loss columns stand in for rock outside the model, conducting heat into
# or out of the boundary cells.
#
# Vertically: a reservoir between explicit layers of the same rock above and
# below (impermeable, finely graded next to the reservoir), against the
# reservoir alone with columns behind its top and bottom faces. Cold water
# cools the reservoir, and the rock warms its top and bottom layers by up to
# some 15 C over what they would be without it. The columns have to follow
# the explicit layers to a fraction of a degree.
#
# Laterally: a sector whose I- face is sealed, so that only heat crosses it,
# into exterior cells that are fine next to the face. With the exterior taken
# from conduction-only columns instead of the parent's temperatures, the sector
# has to follow its parent more closely than with the exterior held at its
# initial temperature.
#
# Which faces get one: with a layer of the reservoir made inactive, only the
# outermost active cells' faces, unless asked for the faces towards the
# inactive layer too; and in a sector meeting its parent across a fault
# thrown a full layer, with columns for its USEFLUX faces, one on each side of
# a boundary cell the FLUX file has faces on, the sides of its non-neighbour
# connections included, and from --heat-loss-faces none on those sides, across
# which the FLUX file conducts.
#
# With TEMP as the last argument, all of it with the sequential temperature
# model instead of THERMAL, in 2-day steps: TEMP's splitting error in 30-day
# steps alone is larger than the tolerances.

flow_bin="$1"
summary_bin="$2"
layers_deck="$3"
columns_deck="$4"
parent_deck="$5"
sector_deck="$6"
fault_parent_deck="$7"
fault_sector_deck="$8"

steps=()
if [[ "${9:-}" == "TEMP" ]]; then
    mkdir -p temp_decks
    for name in layers_deck columns_deck parent_deck sector_deck fault_parent_deck fault_sector_deck; do
        deck="${!name}"
        sed 's/^THERMAL$/TEMP/' "$deck" > "temp_decks/$(basename "$deck")"
        printf -v "$name" '%s' "$(pwd)/temp_decks/$(basename "$deck")"
    done
    steps=(--solver-max-time-step-in-days=2)
fi

# run <dir> <deck> <file to put next to the deck, or ""> [flow options...]
run() {
    local dir="$1" deck="$2" extra="$3"
    shift 3
    rm -rf "$dir"
    mkdir -p "$dir"
    cp "$deck" "$dir/"
    if [[ -n "$extra" ]]; then
        cp "$extra" "$dir/"
    fi
    (cd "$dir" && "$flow_bin" "$(basename "$deck")" --output-dir=. "${steps[@]}" "$@" > run.log 2>&1) || {
        echo "check-heat-loss-columns: run of $(basename "$deck") in ${dir} failed" >&2
        tail -20 "${dir}/run.log" >&2
        exit 1
    }
}

# Values of the given keys at the given days, one line per day: "day v1 v2 ...".
values_at() {
    local smspec="$1" days="$2"
    shift 2
    "$summary_bin" "$smspec" TIME "$@" 2>/dev/null \
        | awk -v days="$days" 'BEGIN { n = split(days, d, " "); for (i = 1; i <= n; ++i) want[d[i]] = 1 }
                               $1 ~ /^[0-9.]+$/ && (($1 + 0) in want) { $1 = $1 + 0; print }'
}

# Largest difference between the values of two such tables, or -1 when they
# do not cover the same days.
worst() {
    paste -d ' ' <(echo "$1") <(echo "$2") \
        | awk 'BEGIN { w = -1 } { n = NF / 2; if ($1 != $(n + 1)) { w = -1; bad = 1; exit }
                                   for (c = 2; c <= n; ++c) { d = $c - $(c + n); if (d < 0) d = -d; if (d > w) w = d } }
               END { print bad ? -1 : w }'
}

days="90 180 270 360"

# Vertical: explicit layers against columns.
run layers "$layers_deck" ""
run columns "$columns_deck" "" --heat-loss-faces=Z-,Z+
run adiabatic "$columns_deck" ""
layers_base="$(basename "$layers_deck" .DATA)"
columns_base="$(basename "$columns_deck" .DATA)"
grep -q "Heat-loss columns behind 400 boundary faces (Z-: 200, Z+: 200)" "columns/${columns_base}.PRT" || {
    echo "check-heat-loss-columns: expected 400 columns behind the top and bottom faces" >&2
    exit 1
}

layer_keys=() column_keys=()
for i in 4 6 10; do
    for k in 1 3 5; do
        layer_keys+=("BTEMP:${i},5,$((k + 10))")
        column_keys+=("BTEMP:${i},5,${k}")
    done
done
reference="$(values_at "layers/${layers_base}.SMSPEC" "$days" "${layer_keys[@]}")"
columns_worst="$(worst "$reference" "$(values_at "columns/${columns_base}.SMSPEC" "$days" "${column_keys[@]}")")"
adiabatic_worst="$(worst "$reference" "$(values_at "adiabatic/${columns_base}.SMSPEC" "$days" "${column_keys[@]}")")"

# Laterally: a sector with columns behind its boundary, against its parent.
parent_base="$(basename "$parent_deck" .DATA)"
sector_base="$(basename "$sector_deck" .DATA)"
run parent "$parent_deck" ""
for mode in initial column; do
    run "sector_${mode}" "$sector_deck" "parent/${parent_base}.FLUX" --flux-boundary-temperature="$mode"
done
sector_keys=("BTEMP:6,5,3" "BTEMP:6,5,1" "BTEMP:7,5,3" "BTEMP:10,5,3")
parent_values="$(values_at "parent/${parent_base}.SMSPEC" "$days" "${sector_keys[@]}")"
initial_worst="$(worst "$parent_values" "$(values_at "sector_initial/${sector_base}.SMSPEC" "$days" "${sector_keys[@]}")")"
column_worst="$(worst "$parent_values" "$(values_at "sector_column/${sector_base}.SMSPEC" "$days" "${sector_keys[@]}")")"

# Faces: a reservoir layer made inactive, by default and with interior faces.
mkdir -p inactive
sed "s/^PROPS$/EQUALS\n 'ACTNUM' 0 1 20 1 10 3 3 \/\n\/\nPROPS/" "$columns_deck" > "inactive/${columns_base}.DATA"
run inactive_outer "inactive/${columns_base}.DATA" "" --heat-loss-faces=Z-,Z+
run inactive_all "inactive/${columns_base}.DATA" "" --heat-loss-faces=Z-,Z+ --heat-loss-interior-faces=true
expect_log() {
    grep -q -F "$2" "$1" || {
        echo "check-heat-loss-columns: expected '$2' in $1" >&2
        grep -h 'Heat-loss columns' "$1" >&2 || true
        exit 1
    }
}
expect_log "inactive_outer/${columns_base}.PRT" "Heat-loss columns behind 400 boundary faces (Z-: 200, Z+: 200)"
expect_log "inactive_outer/${columns_base}.PRT" "400 faces towards inactive cells inside the grid left without"
expect_log "inactive_all/${columns_base}.PRT" "Heat-loss columns behind 800 boundary faces (Z-: 400, Z+: 400)"

# Faces: a sector meeting its parent across a fault with throw, where every
# boundary cell has a face of the FLUX file's on its own face, to its
# Cartesian neighbour, besides the non-neighbour connection to the cell it
# touches. With the parent's (4,1,4) inactive, (3,1,4) meets the parent
# through its connection alone.
fault_parent_base="$(basename "$fault_parent_deck" .DATA)"
fault_sector_base="$(basename "$fault_sector_deck" .DATA)"
run fault_parent "$fault_parent_deck" ""
run fault_sector "$fault_sector_deck" "fault_parent/${fault_parent_base}.FLUX" \
    --heat-loss-faces=X-,X+ --flux-boundary-temperature=column
expect_log "fault_sector/${fault_sector_base}.PRT" "Heat-loss columns behind 8 boundary faces (X-: 4, USEFLUX faces: 4)"
mkdir -p fault_inactive
sed "s/^PROPS$/EQUALS\n 'ACTNUM' 0 4 4 1 1 4 4 \/\n\/\nPROPS/" "$fault_parent_deck" \
    > "fault_inactive/${fault_parent_base}.DATA"
run fault_inactive_parent "fault_inactive/${fault_parent_base}.DATA" ""
run fault_inactive_column "$fault_sector_deck" "fault_inactive_parent/${fault_parent_base}.FLUX" \
    --heat-loss-faces=X-,X+ --flux-boundary-temperature=column
expect_log "fault_inactive_column/${fault_sector_base}.PRT" "Heat-loss columns behind 8 boundary faces (X-: 4, USEFLUX faces: 4)"
run fault_inactive_faces "$fault_sector_deck" "fault_inactive_parent/${fault_parent_base}.FLUX" \
    --heat-loss-faces=X-,X+
expect_log "fault_inactive_faces/${fault_sector_base}.PRT" "Heat-loss columns behind 4 boundary faces (X-: 4)"
expect_log "fault_inactive_faces/${fault_sector_base}.PRT" "1 faces where the sector meets its parent through a non-neighbour connection left without"

echo "check-heat-loss-columns: vertical, columns ${columns_worst} C and no columns ${adiabatic_worst} C" \
     "off the explicit layers; lateral, columns ${column_worst} C and initial exterior" \
     "${initial_worst} C off the parent"

awk -v got="$adiabatic_worst" 'BEGIN { exit !(got > 5.0) }' || {
    echo "check-heat-loss-columns: without columns the reservoir is only ${adiabatic_worst} C off" \
         "the explicit layers, too little for the test to mean anything" >&2
    exit 1
}
awk -v got="$columns_worst" 'BEGIN { exit !(got >= 0 && got < 0.2) }' || {
    echo "check-heat-loss-columns: with columns the reservoir is up to ${columns_worst} C off the" \
         "explicit layers, expected below 0.2" >&2
    exit 1
}
awk -v col="$column_worst" -v ini="$initial_worst" 'BEGIN { exit !(col >= 0 && ini >= 0 && col < 0.1 && 2 * col < ini) }' || {
    echo "check-heat-loss-columns: with columns the sector is up to ${column_worst} C off its parent," \
         "expected below 0.1 and below half the ${initial_worst} C of an exterior at its initial" \
         "temperature" >&2
    exit 1
}
