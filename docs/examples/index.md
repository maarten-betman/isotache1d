# Examples

The repository ships worked examples in the directory `examples/`. Each is
a case file that runs as it is. Soil parameters are illustrative, not site
data.

| Example | Shows | Page |
|---|---|---|
| `embankment.toml` | An embankment in two stages on peat over clay, with drains | [First run with the CLI](../getting-started/quickstart.md), [First run with Python](../getting-started/python.md) |
| `embankment.ipynb` | A notebook tour of the Python package on the same case | [First run with Python](../getting-started/python.md) |
| `terzaghi.toml` | Terzaghi consolidation with `cv` in place of Darcy flow | [Case file reference](../guide/case-file.md) |
| `levels.toml` | A surcharge and a graded crest given as levels at a time, with a target for the settlement after grading; the program fits the fill thickness and finds the surcharge level that meets the target | [Fill placed to a level](../guide/case-file.md#fill-placed-to-a-level), [residual and design](../guide/cli.md#residual-and-design) |
| `reclamation/` | A sand bund in four lifts on soft marine clay, with the seabed under water | [Reclamation bund](reclamation.md) |
| `surcharge-boxes/` | A sand cap placed under water and a surcharge that moves over three work boxes | [Surcharge on work boxes](surcharge-boxes.md) |

The two larger examples have a script `make_case.py` that writes the case
file and a script `plot.py` that draws the deformed cross-section from the
files of `isotache run`.

## Reclamation bund on soft marine clay

![Deformed cross-section of the reclamation bund at four times](../assets/figures/example_reclamation_deformed.png)

Fill placed through water, staged lifts, drains under part of the section
and the loss of weight of fill that settles below the water level.
[Read more](reclamation.md).

## Surcharge that moves from work box to work box

![Deformed cross-section of the work boxes at five times](../assets/figures/example_surcharge_boxes_deformed.png)

Loading, unloading and reloading at the boundary of two work boxes, where
the slope of one surcharge lies in the next box.
[Read more](surcharge-boxes.md).
