# dimensional

A Python toolkit for dimensional analysis. [`Dimension`](dimensional/dimensions.py) tracks powers of the seven SI base dimensions using exact fractions.

## Quick start

Clone the repo and start Python in its root directory. No dependencies beyond the standard library.

```sh
git clone https://github.com/JiayuEllieSu/dimensional.git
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

`dimensional_matrix(quantities)` returns seven SI dimension rows and one column per quantity. For $n$ quantities and matrix rank $r$, exact row reduction gives $n-r$ independent groups. Input order can change the basis.

## Sparse bases

With two diffusivities, the default basis repeats length and time in both groups. Use `sparse=True` to expose their ratio directly.

```python
transport = {"L": length, "T": time, "nu": nu, "alpha": length**2 / time}
print(buckingham_pi(transport, sparse=True))
# [{'nu': 1, 'alpha': -1}, {'L': 2, 'T': -1, 'nu': -1}]
```

The first group is the Prandtl number $\nu/\alpha$ when $\alpha$ is thermal diffusivity. The two groups now use five variable occurrences instead of six.

The solver minimizes the total number of nonzero exponents, then the sum of their absolute values for primitive integer groups. It checks minimal dependencies in increasing size and keeps independent ones. Input order breaks remaining ties. This exact search can be slow for many quantities, so the default still uses row reduction alone.

Run the tests with `python3 -m unittest discover`.

## How fast should a model ship go?

For a 1:100 model in the same water under the same gravity, the answer depends on which effects you want to reproduce.

| Match | Physical effects | Model speed relative to the ship |
| --- | --- | --- |
| Reynolds number $Re = VL/\nu$ | Inertia and viscosity | $100\times$ |
| Froude number $Fr = V/\sqrt{gL}$ | Inertia and gravity | $0.1\times$ |

At the Froude-matched speed, the model’s Reynolds number is only $0.1/100 = 1/1000$ of the ship’s. Speed alone can’t match both.

## Roadmap

- **Group recognition** · Recognize standard groups such as Reynolds, Froude, and Prandtl.
- **Scaling laws** · Solve for exponents when dimensional constraints determine them uniquely.
- **ScaleCheck** · Flag conflicting requirements like the ship example and find the closest match within experimental limits.
