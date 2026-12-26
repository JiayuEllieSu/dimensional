# dimensional

A Python toolkit for dimensional analysis. [`Dimension`](dimensional/dimensions.py) tracks powers of the seven SI base dimensions using exact fractions.

## Quick start

Clone the repo and start Python in its root directory. No dependencies beyond the standard library.

```sh
git clone https://github.com/superposedly/dimensional.git
cd dimensional
python3
```

Check whether the Reynolds and Froude numbers are dimensionless. The variables represent physical dimensions, so you can check the formulas without entering any measurements.

```python
from fractions import Fraction
from dimensional.dimensions import Dimension

length = Dimension(L=1)
time = Dimension(T=1)

speed = length / time
nu = length**2 / time  # kinematic viscosity
g = length / time**2   # gravitational acceleration

re = speed * length / nu
fr = speed / (g * length)**Fraction(1, 2)

print(re.is_dimensionless())  # True
print(fr.is_dimensionless())  # True
print((speed / g).is_dimensionless())  # False (time)
```

Use `Fraction(1, 3)` for an exact cube root. Writing `1/3` gives Python a rounded float.

## Buckingham π

Give each quantity a name and a dimension. Using the variables above, find the independent dimensionless products for a ship.

```python
from dimensional import buckingham_pi, dimensional_matrix

quantities = {"V": speed, "L": length, "nu": nu, "g": g}
print(buckingham_pi(quantities))
# [{'V': 1, 'L': 1, 'nu': -1}, {'V': 2, 'L': -1, 'g': -1}]
```

Each dictionary gives the powers in one product. Here they give $VL/\nu = Re$ and $V^2/(Lg) = Fr^2$. The solver clears fractions to keep exponents integral, so it returns $Fr^2$ instead of $Fr$.

`dimensional_matrix(quantities)` returns seven SI dimension rows and one column per quantity. For $n$ quantities and matrix rank $r$, exact row reduction gives $n-r$ independent groups.[^buckingham] Input order can change the basis.

## Sparse bases

With two diffusivities, the default basis repeats length and time in both groups. Use `sparse=True` to expose their ratio directly.

```python
transport = {"L": length, "T": time, "nu": nu, "alpha": length**2 / time}
print(buckingham_pi(transport, sparse=True))
# [{'nu': 1, 'alpha': -1}, {'L': 2, 'T': -1, 'nu': -1}]
```

The first group is the Prandtl number $\nu/\alpha$ when $\alpha$ is thermal diffusivity. The two groups now use five variable occurrences instead of six.

The solver minimizes the total number of nonzero exponents, then the sum of their absolute values for primitive integer groups. It checks minimal dependencies in increasing size and keeps independent ones.[^sparse] Input order breaks remaining ties. This exact search can be slow for many quantities, so the default still uses row reduction alone.

## Recognizing groups

Label each product in the ship example, keeping the power returned by the solver.

```python
from dimensional import recognize_group

for group in buckingham_pi(quantities):
    match = recognize_group(group, quantities)
    if match:
        print(match.name, match.symbol, match.power)
# Reynolds Re 1
# Froude Fr 2
```

The same function works with sparse bases. It recognizes exact powers and reciprocals of Reynolds (`V L / nu` or `rho V L / mu`), Froude (`V / sqrt(g L)`) and Prandtl (`nu / alpha`).[^white] Unknown products return `None`.

Names supply physical meaning because dimensions alone cannot distinguish viscosity from thermal diffusivity. The matcher checks each dimension and assumes these conventions.

| Physical role | Symbols |
| --- | --- |
| speed | V, v, U, u |
| length | L, D |
| gravity | g |
| kinematic_viscosity | nu, ν |
| thermal_diffusivity | alpha, α |
| density | rho, ρ |
| dynamic_viscosity | mu, μ |

Use role names directly as keys or pass overrides such as `roles={"diameter": "length", "flow": "speed"}` to `recognize_group`. If a symbol means something else, override its role to avoid a misleading match.

## Scaling laws

How does a pendulum's period depend on length and gravity? Using the dimensions from the quick start, solve for the powers of each input.

```python
from dimensional import scaling_law

print(scaling_law(time, {"L": length, "g": g}))
# {'L': Fraction(1, 2), 'g': Fraction(-1, 2)}
```

This gives $T = C\sqrt{L/g}$. For a fixed release angle, quadrupling the length doubles the period. Dimensional analysis leaves the dimensionless factor $C$ unknown.

The solver returns exact fractions and omits zero powers. It raises `ValueError` if the inputs cannot produce the target dimension (length alone cannot give a period) or if the powers are underdetermined (two lengths can enter through an arbitrary ratio).

## ScaleCheck

For a 1:100 model in the same water under the same gravity, the answer depends on which effects you want to reproduce.

| Match | Physical effects | Model speed relative to the ship |
| --- | --- | --- |
| Reynolds number $Re = VL/\nu$ | Inertia and viscosity | $100\times$ |
| Froude number $Fr = V/\sqrt{gL}$ | Inertia and gravity | $0.1\times$ |

At the Froude-matched speed, the model’s Reynolds number is only $0.1/100 = 1/1000$ of the ship’s. Speed alone can’t match both.[^white]

Use `scale_check` with model-to-prototype ratios. Here the model can run at up to the full ship's speed.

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
print(fit.scales["V"])  # 1
print({k: round(v, 4) for k, v in fit.ratios.items()})
# {'Re': 0.01, 'Fr': 10.0}
```

The best compromise here still misses Reynolds by a factor of 100. Even if you raise the speed limit to 200, each target becomes reachable separately but they remain incompatible together.

Supply positive ratios for every variable. Omit `adjust` to check a fixed design or give bounds for one variable. A group matches if its ratio lies between $1/(1+t)$ and $1+t$, where `tolerance` defaults to $10^{-9}$. Use `tolerance=0.05` to allow a factor of 1.05.

The solver minimizes the largest absolute log ratio across the supplied products. Choose the powers you want to compare. For example, using $Fr^2$ directly from Buckingham π gives Froude twice the weight of $Fr$ in this calculation. The solver assumes the supplied groups are dimensionless.

## Equation checking

Check each term in the constant-acceleration equation using the quick start dimensions.

```python
from dimensional import check_equation

motion = {"x": length, "v": speed, "t": time, "a": g}
print(check_equation("x = v*t + 0.5*a*t**2", motion).valid)  # True

result = check_equation("x = v*t + a*t", motion)
print(result.errors[0])
# v*t [L] and a*t [L T^-1] have different dimensions
```

The second term needs another factor of time to give a length. The checker can catch that missing power, but it cannot determine the coefficient 0.5.

Use one `=`, explicit multiplication, and `**` for powers such as `x**(1/3)`. Literal zero can balance any dimension. The checker supports `sqrt` and requires dimensionless arguments for `sin`, `cos`, `tan`, `exp` and `log`. Unknown names and unsupported syntax raise `ValueError`.

## Automatic nondimensionalization

Choose length and speed scales for a momentum equation. The independent reference quantities `L`, `U` and `rho` give the advective time $L/U$ and pressure $\rho U^2$. Dividing through by $\rho U^2/L$ leaves the reciprocal Reynolds number on the viscous term.

```python
from dimensional import Dimension, nondimensionalize

M, L, T = Dimension(M=1), Dimension(L=1), Dimension(T=1)
flow = dict(x=L, t=T, u=L/T, p=M/L/T**2, rho=M/L**3, mu=M/L/T)
r = nondimensionalize(
    "rho*(D(u,t) + u*D(u,x)) = -D(p,x) + mu*D(u,x,2)",
    flow, scales={"x": "L", "u": "U"}, using=["rho"],
)
print(r.equation)
# D(u_nd, t_nd) + u_nd * D(u_nd, x_nd) = -D(p_nd, x_nd) + 1 / Re * D(u_nd, x_nd, 2)
assert r.matches["1/Re"].power == -1
assert r.scales["t"] == "L/U"
print(r.groups)  # {'Re': 'U*L*rho/mu'}
```

For a damped oscillator, choose mass and stiffness to set the time scale. The displacement amplitude remains free.

```python
spring = dict(x=L, t=T, m=M, c=M/T, k=M/T**2)
osc = nondimensionalize("m*D(x,t,2) + c*D(x,t) + k*x = 0", spring, using=["m", "k"])
print(osc.equation)  # D(x_nd, t_nd, 2) + Pi1 * D(x_nd, t_nd) + x_nd = 0
assert "x_ref" in osc.free_scales
print(osc.groups)  # {'Pi1': 'c/(m**(1/2)*k**(1/2))'}
```

- Pass a list of equations to share scales across a system. Both `check_equation` and `nondimensionalize` accept `D(u,x,2,y)` or `D(D(u,x,2),y)` for the mixed derivative. Its multiplier is $S_u/(S_x^2 S_y)$. Differentiate named fields in independent coordinates only.
- Anchor keys, fields and coordinates are variables. List any others in `variables`, e.g. `nondimensionalize("x=v*t", dict(x=L, v=L/T, t=T), scales={"x":"L", "v":"U"}, variables=["t"])`. Remaining symbols are positive constant parameters. Only constant multiplicative scales are supported.
- A new bare anchor symbol inherits its variable's dimension. Compound anchors like `"L/U"` use declared constants or other bare anchors. The solver takes independent symbols from anchors first, then parameters in input order. Set `using` to prioritize or restrict those parameters. Order selects one valid convention.
- Inspect `basis`, `free_scales` (missing references) and `scale_freedom` (independent dimensionless products of candidate references). These products can multiply inferred scales without changing dimensions. Use explicit anchors to choose a physical balance.
- `substitutions` gives each variable in terms of its `_nd` counterpart. Multiply each side of `equations[i]` by `normalizations[i]` to recover its dimensional value. The factor comes from the first term, skipping literal zero. `groups` defines coefficient symbols and `matches` records recognized powers. Pass `roles` to override symbol conventions.

Run the tests with `python3 -m unittest discover`. For a larger numerical check, compare both sides before and after substitution at seeded random values, including derivatives. The error divides the absolute difference by the larger magnitude or 1, whichever is greater.

```python
from tests.test_nondimensional import substitution_errors

errors = list(substitution_errors(samples=1000))
assert len(errors) == 14000 and max(errors) < 1e-11
print(max(errors))
```

## Data collapse

Compare distance measurements from two runs with different reference speeds and lengths.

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

Choose positive reference quantities whose dimensions uniquely determine both scales.
Here the axes are `t*speed/length` and `d/length`. Inspect `x_group` and `y_group`
for the exponents and `curves` for sorted points. Each run needs at least two
distinct scaled x values with no duplicates. The score compares every pair of
curves by linear interpolation at pooled sample locations within their shared
interval. Lower RMSE means closer agreement for the chosen axes.

## Roadmap

- **Dominant balance** · Estimate which terms can be neglected in each regime.
- **Physical law discovery** · Search for dimensionally consistent relationships that fit the data.
- **LaTeX export** · Generate step-by-step derivations in LaTeX.

[^white]: Frank M. White, [*Fluid Mechanics*](https://books.google.com/books?vid=ISBN9780072938449), 6th ed. (McGraw-Hill, 2008), ch. 5, “Dimensional Analysis and Similarity.” See the discussion of dimensionless groups and the limits of model testing.
[^buckingham]: Edgar Buckingham, [“On Physically Similar Systems; Illustrations of the Use of Dimensional Equations”](https://doi.org/10.1103/PhysRev.4.345), *Physical Review* **4** (1914), 345–376.
[^sparse]: Thomas F. Coleman and Alex Pothen, [“The Null Space Problem I. Complexity”](https://doi.org/10.1137/0607059), *SIAM Journal on Algebraic and Discrete Methods* **7** (1986), 527–537. The paper establishes the greedy selection rule for sparsity. Dimensional uses exponent size to break ties.
