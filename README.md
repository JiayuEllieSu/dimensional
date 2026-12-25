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

## How fast should a model ship go?

For a 1:100 model in the same water under the same gravity, the answer depends on which effects you want to reproduce.

| Match | Physical effects | Model speed relative to the ship |
| --- | --- | --- |
| Reynolds number $Re = VL/\nu$ | Inertia and viscosity | $100\times$ |
| Froude number $Fr = V/\sqrt{gL}$ | Inertia and gravity | $0.1\times$ |

At the Froude-matched speed, the model’s Reynolds number is only $0.1/100 = 1/1000$ of the ship’s. Speed alone can’t match both.

## Roadmap

- **Buckingham π** · Compute independent dimensionless groups from a dimensional matrix.
- **Simpler groups** · Use integer optimization to favor fewer variables and smaller exponents. Recognize standard groups such as Reynolds, Froude, and Prandtl.
- **Scaling laws** · Solve for exponents when dimensional constraints determine them uniquely.
- **ScaleCheck** · Flag conflicting requirements like the ship example and find the closest match within experimental limits.
