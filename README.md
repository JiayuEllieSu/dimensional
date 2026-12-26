# dimensional

Dimensional analysis in pure Python. Check equations, derive scaling laws and compare experiments using exact fractional powers of the seven SI base dimensions.

## Quick start

Clone the repository and run Python from its root. Only the standard library is required.

```sh
git clone https://github.com/superposedly/dimensional.git
cd dimensional
python3
```

Check the units of a constant-acceleration equation.

```python
from dimensional import Dimension, check_equation

L, T = Dimension(L=1), Dimension(T=1)
motion = dict(x=L, v=L/T, t=T, a=L/T**2)

print(check_equation("x = v*t + 0.5*a*t**2", motion).valid)  # True
print(check_equation("x = v*t + a*t", motion).errors[0])
# v*t [L] and a*t [L T^-1] have different dimensions
```

The second equation is missing a factor of time. Dimensional analysis can catch that error, but it cannot determine the coefficient 0.5.

## Functions

| Task | Function |
| --- | --- |
| Check that terms have compatible dimensions | [`check_equation`](dimensional/equations.py) |
| Build a dimension matrix or find independent π groups | [`dimensional_matrix`, `buckingham_pi`](#dimensionless-groups) |
| Identify Reynolds, Froude and Prandtl numbers | [`recognize_group`](#dimensionless-groups) |
| Derive power-law exponents | [`scaling_law`](#scaling-laws) |
| Rewrite equations or systems in dimensionless form | [`nondimensionalize`](#nondimensionalization) |
| Check whether a model reproduces full-scale conditions | [`scale_check`](#model-similarity) |
| Compare rescaled experimental curves | [`data_collapse`](#data-collapse) |

## Examples

### Dimensionless groups

Find the independent products for a ship moving through water.[^buckingham]

```python
from dimensional import Dimension, buckingham_pi, recognize_group

L, T = Dimension(L=1), Dimension(T=1)
ship = dict(V=L/T, L=L, nu=L**2/T, g=L/T**2)

for group in buckingham_pi(ship):
    match = recognize_group(group, ship)
    if match:
        print(match.name, match.power)
# Reynolds 1
# Froude 2
```

The integer powers give $Re = VL/\nu$ and $Fr^2 = V^2/(Lg)$. Use `sparse=True` in `buckingham_pi` to minimize the number of nonzero exponents.[^sparse] For custom names, pass `roles={"flow": "speed"}` to `recognize_group`.

### Scaling laws

How does a pendulum’s period depend on length and gravity?

```python
from dimensional import Dimension, scaling_law

L, T = Dimension(L=1), Dimension(T=1)
print(scaling_law(T, {"L": L, "g": L/T**2}))
# {'L': Fraction(1, 2), 'g': Fraction(-1, 2)}
```

At a fixed release angle, $T = C\sqrt{L/g}$. Quadrupling the length doubles the period. The solver raises `ValueError` if there is no unique set of exponents.

### Nondimensionalization

Use mass and stiffness to set the time scale of a damped oscillator. `D(x,t,2)` denotes the second derivative of displacement with respect to time.

```python
from dimensional import Dimension, nondimensionalize

M, L, T = Dimension(M=1), Dimension(L=1), Dimension(T=1)
spring = dict(x=L, t=T, m=M, c=M/T, k=M/T**2)
osc = nondimensionalize("m*D(x,t,2) + c*D(x,t) + k*x = 0", spring, using=["m", "k"])
print(osc.equation)  # D(x_nd, t_nd, 2) + Pi1 * D(x_nd, t_nd) + x_nd = 0
print(osc.groups)  # {'Pi1': 'c/(m**(1/2)*k**(1/2))'}
```

Pass a list of equations to share scales across a system. Inspect `free_scales` for quantities that still need a reference value.

### Model similarity

A 1:100 ship model in the same water and gravity needs 100 times the ship’s speed to match Reynolds and one tenth to match Froude.[^white] Check which targets are reachable with a speed limit equal to the ship’s speed.

```python
from dimensional import scale_check

groups = {
    "Re": {"V": 1, "L": 1, "nu": -1},
    "Fr": {"V": 1, "L": -0.5, "g": -0.5},
}
fixed = {"L": 0.01, "nu": 1, "g": 1}
fit = scale_check(groups, fixed, adjust={"V": (0.01, 1)})
print(fit.individual)  # {'Re': False, 'Fr': True}
print(fit.matched)     # False
```

### Data collapse

Compare two runs using $tV/L$ and $d/L$ as the axes.

```python
from dimensional import Dimension, data_collapse

L, T = Dimension(L=1), Dimension(T=1)
runs = [
    [dict(t=t, d=2*t, speed=2, length=4) for t in (0, 1, 2)],
    [dict(t=t, d=3*t, speed=3, length=3) for t in (0, 0.5, 1)],
]
result = data_collapse(runs, dict(t=T, d=L, speed=L/T, length=L),
                       x="t", y="d", scales=["speed", "length"])
print(result.rmse)  # 0.0
```

Choose positive reference quantities that uniquely determine both scales. Each run needs at least two points with distinct scaled x values. The score measures pairwise error over the shared interval using linear interpolation. Zero means the curves agree at every comparison point.

## Tests

```sh
python3 -m unittest discover
```

## Roadmap

- Automatic selection of data collapse axes
- Physical law discovery
- Dominant balance analysis
- LaTeX export

[^white]: Frank M. White, [*Fluid Mechanics*](https://books.google.com/books?vid=ISBN9780072938449), 6th ed. (McGraw-Hill, 2008), ch. 5, “Dimensional Analysis and Similarity.”
[^buckingham]: Edgar Buckingham, [“On Physically Similar Systems; Illustrations of the Use of Dimensional Equations”](https://doi.org/10.1103/PhysRev.4.345), *Physical Review* **4** (1914), 345–376.
[^sparse]: Thomas F. Coleman and Alex Pothen, [“The Null Space Problem I. Complexity”](https://doi.org/10.1137/0607059), *SIAM Journal on Algebraic and Discrete Methods* **7** (1986), 527–537.
