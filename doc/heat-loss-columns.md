# Heat-loss columns

In a thermal run (`THERMAL` or `TEMP`), the rock above and below the model,
or beyond a sector's boundary, exchanges heat with the boundary cells by
conduction. Without it the model's top and bottom are insulated, and cold
water injected near them cools the reservoir there too much. Heat-loss columns
add that rock without gridding it: a one-dimensional column of rock behind
each chosen boundary face, along the face's normal.

## Use

```bash
flow_energy CASE.DATA --heat-loss-faces=Z-,Z+
```

`--heat-loss-faces` lists the directions whose boundary faces get a column:
`X-`, `X+`, `Y-`, `Y+`, `Z-`, `Z+` (or `I`, `J`, `K`). With depth growing
with K, `Z-` is the top of the model and `Z+` its bottom. In each of those
directions, the outermost active cell on every grid line gets one on its
face: the topmost active cell of each column for `Z-`, the bottommost for
`Z+`, and the same along the rows for the lateral directions.

A face towards an inactive cell inside the grid does not get one unless
`--heat-loss-interior-faces=true`. Where MINPV or ACTNUM removed a thin
layer and PINCH does not join the cells on either side, they face each other
across it, and a column on each would stand for rock at the initial
temperature where there is reservoir a short way off: in a cooled region
with many such layers, every one of them would warm it. (With PINCH the
cells are joined across the layer as if they touched, for heat as well as
flow, and have no such faces.) Behind a thick inactive layer, a shale say, a
column is a fair model, and the option gives one.

A face with a BCCON boundary condition, as geomechanics decks have on every
side, conducts through its column while BCPROP keeps it closed to flow (type
`NONE`), and follows its own boundary condition otherwise. In a USEFLUX
sector, the faces with boundary data get columns only with
`--flux-boundary-temperature=column` (see the
[sector documentation](sector/03-technical.md#run-time-parameters)). Each
side of a boundary cell on which the FLUX file has faces then gets one,
through the cell's own face there, and it stands in for the parent beyond
as far as heat goes: the file's faces on that side, the non-neighbour
connections across a fault with throw included, take their exterior
temperature from it and conduct no heat of their own. Without that option,
no face on a side where the sector meets its parent through a non-neighbour
connection gets a column from `--heat-loss-faces`: the FLUX file conducts
heat across those connections, and a column would conduct it a second
time.

| Parameter | Default | Meaning |
|:--|:--|:--|
| `--heat-loss-faces` | none | Directions of the faces that get a column. |
| `--heat-loss-interior-faces` | false | Also the faces towards inactive cells inside the grid. |
| `--heat-loss-column-cells` | 20 | Cells per column. |
| `--heat-loss-column-growth` | 1.3 | Size ratio of neighbouring cells, from the face outwards. |
| `--heat-loss-column-length` | 0 | Column length [m]; 0 for five thermal diffusion lengths over the whole schedule. |
| `--heat-loss-thermal-conductivity` | −1 | Of the column's rock [W/(m K)]; negative for the boundary cell's. |
| `--heat-loss-heat-capacity` | −1 | Of the column's rock [J/(m3 K)]; negative for the boundary cell's, fluids included. |

The run logs the number of columns per direction and their length, how many
faces it left without one and why, and at every report step the heat that
has gone into the rock outside the model (negative when the rock heats the
model).

## Model

A column starts at the boundary cell's initial temperature and is held at it
at its far end, which the default length keeps out of reach of any change.
Its rock is at rest: no fluid flows through it. Its cells grow
geometrically from the face, so that the thin first cells resolve the steep
temperature profile next to it.

Over a time step, the column is solved implicitly together with the
boundary cell. Since the column is linear, its unknowns are eliminated before
the step: the cell sees a conductance `K` and an exterior temperature `T_ext`,
and the heat leaving it through the face is `K (T_cell - T_ext)`, exactly as
the coupled system would give it. They are imposed as a thermal boundary
condition, through the face's boundary thermal half-transmissibility and the
exterior temperature. At the end of the step the column takes the heat that
actually crossed the face, so energy is conserved. The cost is that of a
thermal boundary condition per face; the number of unknowns does not change.

## Accuracy

Against the semi-infinite solution for a face cooled by 60 K, with the
default discretisation, the heat after ten years is 0.5 % and its rate
0.3 % low, and 30-day steps give 1 % less heat than 1-day ones
(`tests/test_HeatLossColumns.cpp`). A reservoir with columns at its top and
bottom follows the same reservoir between explicit, finely graded layers of
its rock to within 0.05 °C, where without them its top and bottom layers end
up to 15 °C too cold (`tests/check-heat-loss-columns.sh`). With `TEMP` in
2-day steps, to within 0.06 °C against 17 °C; in 30-day steps `TEMP`'s own
splitting error, the same with and without columns, is several degrees.

## Limitations

* Fully implicit (`THERMAL`) and sequential (`TEMP`) thermal runs. With
  `TEMP` the columns join the temperature solve that follows each flow
  step, as everything thermal does there.
* Not restarted: a restarted run starts its columns afresh.
* One-dimensional: no conduction along the rock outside the model, which is
  small where the cooled region is much wider than the depth the cooling
  reaches into the rock.
* A USEFLUX side's column covers the boundary cell's whole face there,
  whichever of the parent's cells it touches, and none at all for a
  flux-mode FLUX file, whose faces keep the parent's temperature.
* Untested with the GPU assembly.
