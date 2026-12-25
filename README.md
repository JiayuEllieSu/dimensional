# dimensional

A symbolic dimensional analysis toolkit for physics, engineering, and applied mathematics.

`dimensional` aims to automate the process of extracting mathematical structure from physical quantities through exact linear algebra, symbolic computation, and integer optimization.

The project explores how dimensional constraints can be used to derive scaling laws, reduce the number of independent physical parameters, and identify physically meaningful dimensionless quantities.

## Motivation

Dimensional analysis is a fundamental tool in theoretical and experimental physics. It allows us to investigate physical systems even when their governing equations are unknown or difficult to solve.

The Buckingham Pi theorem provides a systematic method for constructing dimensionless quantities. However, the resulting groups are generally nonunique, and a conventional null-space basis may produce expressions that are unnecessarily complicated or difficult to interpret.

This project investigates computational methods for systematically identifying simpler and more interpretable dimensionless representations of physical systems.

## Planned Features

- Find a basis of independent dimensionless groups with as few nonzero exponents as possible.
- Use integer optimization to minimize the sum of the absolute values of the exponents.
- Rank candidate groups by how easily they can be interpreted in the physical system under study.
- Automatically derive scaling laws when dimensional constraints determine the exponents uniquely.
- Recognize standard dimensionless numbers such as the Reynolds, Froude, and Prandtl numbers.

### ScaleCheck

ScaleCheck is a planned module for testing whether a scale model can reproduce the physical conditions of a full-size system. Given a scale ratio, fixed experimental conditions, and a set of dimensionless numbers to match, it will solve for the remaining parameters.

For example, how fast should a 1:100 ship model move through the same water under the same gravity? Let $L$ be hull length, $V$ speed, $\nu$ kinematic viscosity, and $g$ gravitational acceleration.

| Similarity condition | Required model speed |
| --- | --- |
| Match the Reynolds number $Re = VL/\nu$ | 100 times the full-size ship's speed |
| Match the Froude number $Fr = V/\sqrt{gL}$ | 0.1 times the full-size ship's speed |

No single speed satisfies both conditions. Matching the Froude number would leave the model's Reynolds number at just 1/1,000 of the full-size value.

When exact similarity is impossible, ScaleCheck will identify the conflicting constraints, suggest which parameters to vary, and estimate the closest achievable match given the user's priorities and experimental limits.

## Applications

- Fluid mechanics and hydrodynamic similarity
- Classical and continuum mechanics
- Heat and mass transfer
- Wave propagation
- Turbulence and characteristic scales
- Electromagnetism
- Astrophysics
- Experimental design and physical modeling

## Project Status

The project is in early development.

## Roadmap

- [x] Implement basic dimensional arithmetic with rational exponents.
- [ ] Construct dimensional matrices and compute Buckingham Pi groups.
- [ ] Find sparse bases using integer optimization.
- [ ] Recognize standard dimensionless numbers.
- [ ] Solve scale-model similarity constraints with ScaleCheck.
- [ ] Diagnose conflicts and optimize experimental designs under practical limits.
