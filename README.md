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

This project is currently in the design and development stage. 
