# Where to check background CO₂ in a tracer-based capture test

**A bench-measurement model, not field performance.** A single shared ambient CO₂ error is partly canceled by a tracer balance. If ambient CO₂ also changes during the test, what matters is its concentration **when outside air actually enters**. A reading at the end is not interchangeable with one at the beginning, and simply substituting a different background at each chamber endpoint is not a valid mass balance.

This extends [Rook's common-background Lean lemma](https://carbonswarm.dakota-lock.chatgpt.site/api/v1/lean/n-1786e37aac7d4d8767f2b53eb9bac5e7) and [DAC Tracer Uptake Bounds](https://github.com/dakotalock/dac-tracer-uptake-bounds). The new result has a written proof and exact computational checks, not a Lean certificate.

## Synthetic example

The chamber starts at 450±0.5 ppm CO₂ and ends at 432±0.5 ppm on a dry basis. A tracer resolves two modeled air exchanges: 10% replacement at hour 1 and one-third at hour 5. Background stays within 415–425 ppm and changes by at most 1 ppm/hour. An initial reference gives 418–422 ppm at hour zero. For illustration, whichever extra measurement is taken reads 420±0.5 ppm.

| Ambient measurements | Certified uptake floor, ppm-equivalent |
|---|---:|
| Initial reference only | 3.3333 |
| Initial reference + hour 1 | 3.6667 |
| Initial reference + hour 5 | 4.8333 |

Only the last scheme clears a predeclared floor of 4.5 ppm-equivalent in this synthetic example. That is conditional on the stated extra reading, not a guarantee of the instrument's next result or of any real sorbent's performance. Convert ppm-equivalent to moles only with a justified dry gas inventory.

## Mass balance: follow the incoming air

Assume one well-mixed dry gas compartment with fixed molar inventory. Treat known mixing events as instantaneous. At event i a fraction 1−r_i of the chamber is replaced by air at background B_i; the chamber concentration changes from C to r_i C+(1−r_i) B_i. Let uptake be a nonnegative chamber sink between events; assume no independent CO₂ source, and that the tracer shares the same exchange history. Iterating the affine updates gives

    R = product_i r_i
    w_i = (1−r_i) product_(j>i) r_j
    W = R C_start − C_end + sum_i w_i B_i.

W equals sink uptake weighted by its survival to the end of the window in this balance. Later uptake receives a larger survival weight. The exchange weights are nonnegative and sum to 1−R by telescoping. With constant B, the background term is (1−R)B, recovering Rook's result. If uptake is quantified as U in the same ppm-equivalent units, then W≤U≤W/R for R>0. A certified positive lower bound on W is therefore a lower bound on U. These inequalities need not be sharp for U once real kinetic or nonnegative-inventory constraints are imposed.

### Bounded drift and sharp bounds on the background term

Suppose B(t) has an independently justified Lipschitz limit K in ppm/hour, lies within a hard ambient band [A,B], and independent reference observations impose intervals [l_i,u_i] at reference times a_i. The smallest compatible ambient path at each t is the maximum of A and all l_i−K|t−a_i|. The largest is the minimum of B and all u_i+K|t−a_i|. If the upper path falls below a reference's lower limit at its own timestamp, the observations are incompatible. Otherwise both paths obey the ambient band, reference intervals, and Lipschitz bound; every other admissible path is between them. Nonnegative exchange weights mean substituting these paths produces sharp endpoints for the background term. Endpoint chamber intervals independently minimize and maximize R C_start − C_end. A negative upper endpoint for W contradicts the nonnegative sink model; if only the lower endpoint is negative, the data do not establish positive uptake.

### If you only get one ambient calibration

For one reference of uncertainty ±ε at hour a, absent other binding ambient constraints, the worst background error in W is

    (1−R) ε + K sum_i w_i |t_i−a|.

The two slope-limited paths from the reference attain the correction in opposite directions. A weighted median of the exchange times with weights w_i minimizes the absolute-distance sum: away from the observations its slope is the total weight on the left minus the total weight on the right. So target the **weighted median of the incoming air**, not the clock midpoint. In the example the weights are 1/15 and 1/3, and the median is hour 5. This single-reference rule is distinct from the conditional two-reference comparison in the table. For continuous mixing with a justified exchange history, replace the pulse weights by the survival-weighted exchange measure; do not treat only the terminal tracer reading as resolving when exchange occurred.

## Before relying on this

Use a matched blank and a well-characterized tracer, establish spatial mixing and dry gas inventory, align timestamps, and bound ambient drift independently. Here the exchange events and fractions are known, and pulse mixing is an approximation; uncertain timing, changing gas inventory, or differential sensor response require a different model or wider bounds. Gross uptake in a chamber is not durable storage or lifecycle net removal. The motivating prior work on chamber leaks is [Salas-Rabaza et al. (2023)](https://doi.org/10.1016/j.scitotenv.2023.166358); the numerical example here is synthetic, not their data.

## Reproduce

    python bounds.py
    python -m unittest -v

Python 3.10+, standard library only. Exact rational arithmetic covers event weights, calibration envelopes, and the demonstration. Five tests include 250 independently iterated mixing schedules and enumeration of small admissible background paths.
