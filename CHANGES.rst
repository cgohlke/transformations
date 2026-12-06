..
  This file is updated by setup.py. Do not edit.

Revisions
=========

2026.12.6

- Allow disabling the C extension via environment variable.
- Fix crashes in C extension (non-ASCII axes, mismatched output arrays).
- Fix C functions reading byte-swapped arrays or writing read-only arrays.
- Fix C and Python implementations returning different results.
- Accept 3x3 matrices and numpy integer axes in C functions.
- Use scale-invariant singularity test in C inverse_matrix.
- Use common array converters and helper functions in C extensions.
- Fix projection_from_matrix for perspective planes through origin.
- Fix shear_from_matrix for identity matrix or two eigenvectors.
- Fix Python quaternion_from_matrix with 3x3 matrix and isprecise.
- Return non-negative real part from C quaternion_from_matrix (#1).
- Avoid points at infinity in _from_matrix functions.
- Raise ValueError for invalid matrices, vectors, and axes (breaking).
- Improve docstrings and examples.
- Add type hints.

2026.8.8

- Fix code review issues.
- Make C extension ABI3 and free-threading compatible.
- Drop support for Python 3.11 and numpy 2.0 (SPEC0).
- Support Python 3.15.

2026.1.18

- Use multi-phase initialization.
- Improve code quality.

2025.8.1

- Drop support for Python 3.10, support Python 3.14.

2025.1.1

- Drop support for Python 3.9, support Python 3.13.

2024.5.24

- Fix docstring examples not correctly rendered on GitHub.

2024.4.24

- Support NumPy 2.

2024.1.6

- Remove support for Python 3.8 and numpy 1.22 (NEP 29).

2022.9.26

- Add dimension check on superimposition_matrix (#2).

2022.8.26

- Update metadata
- Remove support for Python 3.7 (NEP 29).

2021.6.6

- Remove support for Python 3.6 (NEP 29).

2020.1.1

- Remove support for Python 2.7 and 3.5.

2019.4.22

- Fix setup requirements.
