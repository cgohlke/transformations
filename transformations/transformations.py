# transformations.py

# Copyright (c) 2006-2026, Christoph Gohlke
# All rights reserved.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:
#
# 1. Redistributions of source code must retain the above copyright notice,
#    this list of conditions and the following disclaimer.
#
# 2. Redistributions in binary form must reproduce the above copyright notice,
#    this list of conditions and the following disclaimer in the documentation
#    and/or other materials provided with the distribution.
#
# 3. Neither the name of the copyright holder nor the names of its
#    contributors may be used to endorse or promote products derived from
#    this software without specific prior written permission.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
# AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
# IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
# ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
# LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
# CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
# SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
# INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
# CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
# ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
# POSSIBILITY OF SUCH DAMAGE.

# Any code or documentation derived from this source or its documentation,
# including ports, translations, and reimplementations, whether produced by
# humans or AI, MUST retain the above copyright notice and the full
# BSD-3-Clause license text.

"""Homogeneous transformation matrices and quaternions.

Transformations is a Python library for calculating 4x4 matrices for
translating, rotating, reflecting, scaling, shearing, projecting,
orthogonalizing, and superimposing arrays of 3D homogeneous coordinates
as well as for converting between rotation matrices, Euler angles,
and quaternions. Also includes an Arcball control object and
functions to decompose transformation matrices.

:Author: `Christoph Gohlke <https://www.cgohlke.com>`_
:License: BSD-3-Clause
:Version: 2026.12.6
:DOI: `10.5281/zenodo.24885467 <https://doi.org/10.5281/zenodo.24885467>`_

Quickstart
----------

Install the transformations package and all dependencies from the
`Python Package Index <https://pypi.org/project/transformations/>`_::

    python -m pip install -U transformations

See `Examples`_ and
`Documentation <https://www.cgohlke.com/docs/transformations/>`_
for using the programming interface.

Source code and support are available on
`GitHub <https://github.com/cgohlke/transformations>`_.

Requirements
------------

This revision was tested with the following requirements and dependencies
(other versions may work):

- `CPython <https://www.python.org>`_ 3.12.10, 3.13.17, 3.14.10, 3.15.2 64-bit
- `Numpy <https://pypi.org/project/numpy>`_ 2.5.5

Revisions
---------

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

- …

Refer to the CHANGES file for older revisions.

Notes
-----

Set the environment variable ``TRANSFORMATIONS_NO_C_EXTENSION`` to ``1``
before importing the package to use the Python implementation exclusively,
instead of the more performant C extension.

Matrices (M) can be inverted using ``numpy.linalg.inv(M)``, be concatenated
using ``numpy.dot(M0, M1)``, or transform homogeneous coordinate arrays (v)
using ``numpy.dot(M, v)`` for shape (4, -1) column vectors, respectively
``numpy.dot(v, M.T)`` for shape (-1, 4) row vectors ("array of points").

This module follows the "column vectors on the right" and "row major storage"
(C contiguous) conventions. The translation components are in the right column
of the transformation matrix, M[:3, 3].
The transpose of the transformation matrices may have to be used to interface
with other graphics systems, such as OpenGL's glMultMatrixd(). See also [16].

Calculations are carried out with numpy.float64 precision.

Vector, point, quaternion, and matrix function arguments are expected to be
"array like": tuple, list, or numpy arrays.

Return types are numpy arrays unless specified otherwise.

Angles are in radians unless specified otherwise.

Quaternions w+ix+jy+kz are represented as [w, x, y, z].

A triple of Euler angles can be applied/interpreted in 24 ways, which can
be specified using a 4 character string or encoded 4-tuple:

  *Axes 4-string*, for example 'sxyz' or 'ryxy':

  - first character : rotations are applied to 's'tatic or 'r'otating frame
  - remaining characters : successive rotation axis 'x', 'y', or 'z'

  *Axes 4-tuple*, for example (0, 0, 0, 0) or (1, 1, 1, 1):

  - inner axis: code of axis ('x':0, 'y':1, 'z':2) of rightmost matrix.
  - parity : even (0) if inner axis 'x' is followed by 'y', 'y' is followed
    by 'z', or 'z' is followed by 'x'. Otherwise odd (1).
  - repetition : first and last axis are same (1) or different (0).
  - frame : rotations are applied to static (0) or rotating (1) frame.

Other modules for 3D transformations and quaternions:

- `Pytransform3d <https://github.com/dfki-ric/pytransform3d>`_
- `Scipy.spatial.transform
  <https://github.com/scipy/scipy/tree/main/scipy/spatial/transform>`_
- `Transforms3d <https://github.com/matthew-brett/transforms3d>`_
  (includes most code of this module)
- `Numpy-quaternion <https://github.com/moble/quaternion>`_
- `Blender.mathutils <https://docs.blender.org/api/master/mathutils.html>`_

References
----------

1.  Matrices and transformations. Ronald Goldman.
    In "Graphics Gems I", pp 472-475. Morgan Kaufmann, 1990.
2.  More matrices and transformations: shear and pseudo-perspective.
    Ronald Goldman. In "Graphics Gems II", pp 338-341. Morgan Kaufmann, 1991.
3.  Decomposing a matrix into simple transformations. Spencer Thomas.
    In "Graphics Gems II", pp 320-323. Morgan Kaufmann, 1991.
4.  Recovering the data from the transformation matrix. Ronald Goldman.
    In "Graphics Gems II", pp 324-331. Morgan Kaufmann, 1991.
5.  Euler angle conversion. Ken Shoemake.
    In "Graphics Gems IV", pp 222-229. Morgan Kaufmann, 1994.
6.  Arcball rotation control. Ken Shoemake.
    In "Graphics Gems IV", pp 175-192. Morgan Kaufmann, 1994.
7.  Representing attitude: Euler angles, unit quaternions, and rotation
    vectors. James Diebel. 2006.
8.  A discussion of the solution for the best rotation to relate two sets
    of vectors. W Kabsch. Acta Cryst. 1978. A34, 827-828.
9.  Closed-form solution of absolute orientation using unit quaternions.
    BKP Horn. J Opt Soc Am A. 1987. 4(4):629-642.
10. Quaternions. Ken Shoemake.
    http://www.sfu.ca/~jwa3/cmpt461/files/quatut.pdf
11. From quaternion to matrix and back. JMP van Waveren. 2005.
    http://www.intel.com/cd/ids/developer/asmo-na/eng/293748.htm
12. Uniform random rotations. Ken Shoemake.
    In "Graphics Gems III", pp 124-132. Morgan Kaufmann, 1992.
13. Quaternions in molecular modeling. CFF Karney.
    J Mol Graph Mod, 25(5):595-604
14. New method for extracting the quaternion from a rotation matrix.
    Itzhack Y Bar-Itzhack, J Guid Contr Dynam. 2000. 23(6): 1085-1087.
15. Multiple View Geometry in Computer Vision. Hartley and Zisserman.
    Cambridge University Press; 2nd Ed. 2004. Chapter 4, Algorithm 4.7, p 130.
16. Column Vectors vs. Row Vectors.
    http://steve.hollasch.net/cgindex/math/matrix/column-vec.html

Examples
--------

Combine translation, rotation, and scaling into one matrix.
The rightmost matrix is applied first:

>>> T = translation_matrix([1, 2, 3])
>>> R = rotation_matrix(math.pi / 2, [0, 0, 1])
>>> S = scale_matrix(2)
>>> M = concatenate_matrices(T, R, S)
>>> numpy.allclose(M, T @ R @ S)
True

Transform a point given as homogeneous column vector:

>>> numpy.allclose(M @ [1, 0, 0, 1], [1, 4, 3, 1])
True

Transform an array of points given as rows:

>>> points = numpy.array([[0, 0, 0, 1], [1, 0, 0, 1]])
>>> numpy.allclose(points @ M.T, [[1, 2, 3, 1], [1, 4, 3, 1]])
True

Invert the transformation:

>>> numpy.allclose(inverse_matrix(M) @ [1, 4, 3, 1], [1, 0, 0, 1])
True

Decompose the matrix into scale, shear, Euler angles, translation,
and perspective, and compose it again:

>>> scale, shear, angles, translate, perspective = decompose_matrix(M)
>>> scale.round(4), translate.round(4)
(array([2., 2., 2.]), array([1., 2., 3.]))
>>> numpy.allclose(angles, [0, 0, math.pi / 2])
True
>>> is_same_transform(M, compose_matrix(scale, shear, angles, translate))
True

Convert between rotation matrix, quaternion, and Euler angles:

>>> q = quaternion_from_matrix(R)
>>> numpy.allclose(q, quaternion_about_axis(math.pi / 2, [0, 0, 1]))
True
>>> numpy.allclose(euler_from_quaternion(q, 'sxyz'), [0, 0, math.pi / 2])
True
>>> numpy.allclose(euler_matrix(0, 0, math.pi / 2, 'sxyz'), R)
True

Find the transformation that maps one point set onto another:

>>> v0 = [[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
>>> v1 = (M @ numpy.vstack([v0, numpy.ones(4)]))[:3]
>>> numpy.allclose(superimposition_matrix(v0, v1, scale=True), M)
True

"""

from __future__ import annotations

__version__ = '2026.12.6'

__all__ = [
    '_AXES2TUPLE',
    '_TUPLE2AXES',
    'Arcball',
    '__version__',
    'affine_matrix_from_points',
    'angle_between_vectors',
    'arcball_constrain_to_axis',
    'arcball_map_to_sphere',
    'arcball_nearest_axis',
    'clip_matrix',
    'compose_matrix',
    'concatenate_matrices',
    'decompose_matrix',
    'euler_from_matrix',
    'euler_from_quaternion',
    'euler_matrix',
    'identity_matrix',
    'inverse_matrix',
    'is_same_quaternion',
    'is_same_transform',
    'orthogonalization_matrix',
    'projection_from_matrix',
    'projection_matrix',
    'quaternion_about_axis',
    'quaternion_conjugate',
    'quaternion_from_euler',
    'quaternion_from_matrix',
    'quaternion_imag',
    'quaternion_inverse',
    'quaternion_matrix',
    'quaternion_multiply',
    'quaternion_real',
    'quaternion_slerp',
    'random_quaternion',
    'random_rotation_matrix',
    'random_vector',
    'reflection_from_matrix',
    'reflection_matrix',
    'rotation_from_matrix',
    'rotation_matrix',
    'scale_from_matrix',
    'scale_matrix',
    'shear_from_matrix',
    'shear_matrix',
    'superimposition_matrix',
    'translation_from_matrix',
    'translation_matrix',
    'unit_vector',
    'vector_norm',
    'vector_product',
]

import math
import os
from typing import TYPE_CHECKING, Any, overload

import numpy

if TYPE_CHECKING:
    from collections.abc import Sequence

    from numpy.typing import ArrayLike, NDArray

RNG = numpy.random.default_rng()


def identity_matrix() -> NDArray[Any]:
    """Return 4x4 identity/unit matrix.

    Returns:
        Homogeneous identity matrix.

    Examples:
        >>> identity_matrix()
        array([[1., 0., 0., 0.],
               [0., 1., 0., 0.],
               [0., 0., 1., 0.],
               [0., 0., 0., 1.]])

    """
    return numpy.identity(4)


def translation_matrix(direction: ArrayLike) -> NDArray[Any]:
    """Return matrix to translate by direction vector.

    Parameters:
        direction:
            Translation vector. Only the first three elements are used.

    Returns:
        Homogeneous translation matrix.

    Examples:
        >>> T = translation_matrix([1, 2, 3])
        >>> T
        array([[1., 0., 0., 1.],
               [0., 1., 0., 2.],
               [0., 0., 1., 3.],
               [0., 0., 0., 1.]])
        >>> T @ [0, 0, 0, 1]
        array([1., 2., 3., 1.])

        Directions, homogeneous coordinates with w = 0, are not translated:

        >>> T @ [1, 0, 0, 0]
        array([1., 0., 0., 0.])

    """
    M = numpy.identity(4)
    M[:3, 3] = numpy.asarray(direction)[:3]
    return M


def translation_from_matrix(matrix: ArrayLike) -> NDArray[Any]:
    """Return translation vector from translation matrix.

    Parameters:
        matrix:
            Homogeneous translation matrix.

    Returns:
        Translation vector of length 3.

    Examples:
        >>> translation_from_matrix(translation_matrix([1, 2, 3]))
        array([1., 2., 3.])

    """
    return numpy.asarray(matrix)[:3, 3].copy()


def reflection_matrix(point: ArrayLike, normal: ArrayLike) -> NDArray[Any]:
    """Return matrix to mirror at plane defined by point and normal vector.

    Parameters:
        point:
            Any point on mirror plane.
        normal:
            Normal vector of mirror plane.

    Returns:
        Homogeneous reflection matrix.

    Examples:
        Mirror at the plane z = 1:

        >>> M = reflection_matrix([0, 0, 1], [0, 0, 1])
        >>> M @ [1, 2, 3, 1]
        array([ 1.,  2., -1.,  1.])

        Points on the plane do not move:

        >>> M @ [1, 2, 1, 1]
        array([1., 2., 1., 1.])

    """
    normal = unit_vector(numpy.asarray(normal)[:3])
    M = numpy.identity(4)
    M[:3, :3] -= 2.0 * numpy.outer(normal, normal)
    M[:3, 3] = (2.0 * numpy.dot(numpy.asarray(point)[:3], normal)) * normal
    return M


def reflection_from_matrix(
    matrix: ArrayLike,
) -> tuple[NDArray[Any], NDArray[Any]]:
    """Return mirror plane point and normal vector from reflection matrix.

    The returned point is any point on the plane in homogeneous coordinates.

    Parameters:
        matrix:
            Homogeneous reflection matrix.

    Returns:
        Tuple of point and normal.

        - point: Any point on mirror plane in homogeneous coordinates.
        - normal: Unit normal vector of mirror plane.

    Examples:
        >>> M = reflection_matrix([0, 0, 1], [0, 0, 1])
        >>> point, normal = reflection_from_matrix(M)
        >>> round(float(point[2]), 4), abs(normal).round(4)
        (1.0, array([0., 0., 1.]))
        >>> is_same_transform(M, reflection_matrix(point, normal))
        True

    """
    M = numpy.asarray(matrix, dtype=numpy.float64)
    # normal: unit eigenvector corresponding to eigenvalue -1
    w, V = numpy.linalg.eig(M[:3, :3])
    i = numpy.where(abs(numpy.real(w) + 1.0) < 1e-8)[0]
    if len(i) == 0:
        msg = 'no unit eigenvector corresponding to eigenvalue -1'
        raise ValueError(msg)
    normal = numpy.real(V[:, i[0]]).squeeze()
    # point: any unit eigenvector corresponding to eigenvalue 1
    w, V = numpy.linalg.eig(M)
    i = numpy.where(abs(numpy.real(w) - 1.0) < 1e-8)[0]
    if len(i) == 0:
        msg = 'no unit eigenvector corresponding to eigenvalue 1'
        raise ValueError(msg)
    # eigenvector with largest w is a finite point
    point = numpy.real(V[:, i[numpy.argmax(abs(numpy.real(V[3, i])))]])
    point /= point[3]
    return point, normal


def rotation_matrix(
    angle: float, direction: ArrayLike, point: ArrayLike | None = None
) -> NDArray[Any]:
    """Return matrix to rotate about axis defined by point and direction.

    Positive angles rotate counterclockwise when looking against direction
    (right-hand rule).

    Parameters:
        angle:
            Rotation angle in radians.
        direction:
            Direction vector of rotation axis.
        point:
            Any point on rotation axis.
            If None, the axis passes through the origin.

    Returns:
        Homogeneous rotation matrix.

    Examples:
        Rotate by 90 degrees about the z axis through point [1, 0, 0].
        The rotation is in the upper-left 3x3 block, the translation needed
        to keep the axis in place is in the right column:

        >>> R = rotation_matrix(math.pi / 2, [0, 0, 1], point=[1, 0, 0])
        >>> R.round(4)
        array([[ 0., -1.,  0.,  1.],
               [ 1.,  0.,  0., -1.],
               [ 0.,  0.,  1.,  0.],
               [ 0.,  0.,  0.,  1.]])

        Transform a homogeneous point (column vector):

        >>> numpy.allclose(R @ [0, 0, 0, 1], [1, -1, 0, 1])
        True

        Transform an array of points (row vectors) with the transposed
        matrix. Points on the axis do not move:

        >>> points = numpy.array([[1, 0, 0, 1], [1, 0, 5, 1], [0, 1, 0, 1]])
        >>> expected = [[1, 0, 0, 1], [1, 0, 5, 1], [0, -1, 0, 1]]
        >>> numpy.allclose(points @ R.T, expected)
        True

    """
    sina = math.sin(angle)
    cosa = math.cos(angle)
    direction = unit_vector(numpy.asarray(direction)[:3])
    # rotation matrix around unit vector
    R = numpy.diag([cosa, cosa, cosa])
    R += numpy.outer(direction, direction) * (1.0 - cosa)
    direction *= sina
    R += numpy.array(
        [
            [0.0, -direction[2], direction[1]],
            [direction[2], 0.0, -direction[0]],
            [-direction[1], direction[0], 0.0],
        ]
    )
    M = numpy.identity(4)
    M[:3, :3] = R
    if point is not None:
        # rotation not around origin
        point = numpy.asarray(point, dtype=numpy.float64)[:3]
        M[:3, 3] = point - numpy.dot(R, point)
    return M


def rotation_from_matrix(
    matrix: ArrayLike,
) -> tuple[float, NDArray[Any], NDArray[Any]]:
    """Return rotation angle and axis from rotation matrix.

    Parameters:
        matrix:
            Homogeneous rotation matrix.

    Returns:
        Tuple of angle, direction, and point.

        - angle: Rotation angle in radians.
        - direction: Unit direction vector of rotation axis.
        - point: Any point on rotation axis in homogeneous coordinates.

        Angle and direction may both be negated compared to the arguments
        used to create the matrix.

    Examples:
        >>> R = rotation_matrix(math.pi / 2, [0, 0, 1], point=[1, 0, 0])
        >>> angle, direction, point = rotation_from_matrix(R)
        >>> math.degrees(angle * direction[2])
        90.0
        >>> is_same_transform(R, rotation_matrix(angle, direction, point))
        True

    """
    R = numpy.asarray(matrix, dtype=numpy.float64)
    R33 = R[:3, :3]
    if numpy.linalg.det(R33) < 0.0:
        msg = 'matrix contains a reflection'
        raise ValueError(msg)
    # direction: unit eigenvector of R33 corresponding to eigenvalue of 1
    w, W = numpy.linalg.eig(R33.T)
    i = numpy.where(abs(numpy.real(w) - 1.0) < 1e-8)[0]
    if len(i) == 0:
        msg = 'no unit eigenvector corresponding to eigenvalue 1'
        raise ValueError(msg)
    direction = numpy.real(W[:, i[-1]]).squeeze()
    # point: unit eigenvector of R corresponding to eigenvalue of 1
    w, Q = numpy.linalg.eig(R)
    i = numpy.where(abs(numpy.real(w) - 1.0) < 1e-8)[0]
    if len(i) == 0:
        msg = 'no unit eigenvector corresponding to eigenvalue 1'
        raise ValueError(msg)
    point = numpy.real(Q[:, i[numpy.argmax(abs(numpy.real(Q[3, i])))]])
    point /= point[3]
    # rotation angle depending on direction
    cosa = (numpy.trace(R33) - 1.0) / 2.0
    if abs(direction[2]) > 1e-8:
        sina = (
            R[1, 0] + (cosa - 1.0) * direction[0] * direction[1]
        ) / direction[2]
    elif abs(direction[1]) > 1e-8:
        sina = (
            R[0, 2] + (cosa - 1.0) * direction[0] * direction[2]
        ) / direction[1]
    else:
        sina = (
            R[2, 1] + (cosa - 1.0) * direction[1] * direction[2]
        ) / direction[0]
    angle = math.atan2(sina, cosa)
    return angle, direction, point


def scale_matrix(
    factor: float,
    origin: ArrayLike | None = None,
    direction: ArrayLike | None = None,
) -> NDArray[Any]:
    """Return matrix to scale by factor around origin in direction.

    Use factor -1 for point symmetry.

    Parameters:
        factor:
            Scaling factor.
        origin:
            Fixed point of scaling.
            If None, the origin is [0, 0, 0].
        direction:
            Direction vector of nonuniform scaling.
            If None, scaling is uniform.

    Returns:
        Homogeneous scaling matrix.

    Examples:
        Scale uniformly by 2 about origin [1, 1, 1]:

        >>> S = scale_matrix(2, origin=[1, 1, 1])
        >>> S @ [2, 2, 2, 1]
        array([3., 3., 3., 1.])

        Scale by 2 along the x axis only:

        >>> S = scale_matrix(2, direction=[1, 0, 0])
        >>> S @ [1, 1, 1, 1]
        array([2., 1., 1., 1.])

        Mirror at origin:

        >>> scale_matrix(-1) @ [1, 2, 3, 1]
        array([-1., -2., -3.,  1.])

    """
    if direction is None:
        # uniform scaling
        M = numpy.diag([factor, factor, factor, 1.0])
        if origin is not None:
            M[:3, 3] = numpy.asarray(origin)[:3]
            M[:3, 3] *= 1.0 - factor
    else:
        # nonuniform scaling
        direction = unit_vector(numpy.asarray(direction)[:3])
        factor = 1.0 - factor
        M = numpy.identity(4)
        M[:3, :3] -= factor * numpy.outer(direction, direction)
        if origin is not None:
            M[:3, 3] = (
                factor * numpy.dot(numpy.asarray(origin)[:3], direction)
            ) * direction
    return M


def scale_from_matrix(
    matrix: ArrayLike,
) -> tuple[float, NDArray[Any], NDArray[Any] | None]:
    """Return scaling factor, origin and direction from scaling matrix.

    Parameters:
        matrix:
            Homogeneous scaling matrix.

    Returns:
        Tuple of factor, origin, and direction.

        - factor: Scaling factor.
        - origin: Fixed point of scaling in homogeneous coordinates.
        - direction: Unit direction vector of nonuniform scaling.
          None for uniform scaling.

    Examples:
        Direction is None for uniform scaling:

        >>> S = scale_matrix(2, origin=[1, 1, 1])
        >>> factor, origin, direction = scale_from_matrix(S)
        >>> round(float(factor), 4), origin.round(4), direction
        (2.0, array([1., 1., 1., 1.]), None)

        For directional scaling, origin is any point on the fixed plane:

        >>> S = scale_matrix(2, origin=[1, 1, 1], direction=[1, 0, 0])
        >>> factor, origin, direction = scale_from_matrix(S)
        >>> round(float(factor), 4), abs(direction).round(4)
        (2.0, array([1., 0., 0.]))
        >>> is_same_transform(S, scale_matrix(factor, origin, direction))
        True

    """
    M = numpy.asarray(matrix, dtype=numpy.float64)
    M33 = M[:3, :3]
    factor = numpy.trace(M33) - 2.0
    try:
        # direction: unit eigenvector corresponding to eigenvalue factor
        w, V = numpy.linalg.eig(M33)
        i = numpy.where(abs(numpy.real(w) - factor) < 1e-8)[0][0]
        direction = numpy.real(V[:, i]).squeeze()
        direction /= vector_norm(direction)
    except IndexError:
        # uniform scaling
        factor = (factor + 2.0) / 3.0
        direction = None
    # origin: any eigenvector corresponding to eigenvalue 1
    w, V = numpy.linalg.eig(M)
    i = numpy.where(abs(numpy.real(w) - 1.0) < 1e-8)[0]
    if len(i) == 0:
        msg = 'no eigenvector corresponding to eigenvalue 1'
        raise ValueError(msg)
    origin = numpy.real(V[:, i[numpy.argmax(abs(numpy.real(V[3, i])))]])
    origin /= origin[3]
    return factor, origin, direction


def projection_matrix(
    point: ArrayLike,
    normal: ArrayLike,
    direction: ArrayLike | None = None,
    perspective: ArrayLike | None = None,
    pseudo: bool = False,  # noqa: FBT001, FBT002
) -> NDArray[Any]:
    """Return matrix to project onto plane defined by point and normal.

    Parameters:
        point:
            Any point on projection plane.
        normal:
            Normal vector of projection plane.
        direction:
            Direction vector of parallel projection.
        perspective:
            Perspective point of perspective projection.
        pseudo:
            Perspective projection preserves relative depth.

    Returns:
        Homogeneous projection matrix.

    Notes:
        The projection is perspective if a perspective point is given,
        parallel if a projection direction is given, or orthogonal otherwise.

        If pseudo is True, perspective projections will preserve relative
        depth such that Perspective = dot(Orthogonal, PseudoPerspective).

    Examples:
        Project onto the xy plane, orthogonally, along direction [1, 0, 1],
        and from perspective point [0, 0, 2]:

        >>> point, normal = [0, 0, 0], [0, 0, 1]
        >>> P = projection_matrix(point, normal)
        >>> P @ [1, 2, 1, 1]
        array([1., 2., 0., 1.])
        >>> P = projection_matrix(point, normal, direction=[1, 0, 1])
        >>> P @ [1, 2, 1, 1]
        array([0., 2., 0., 1.])
        >>> P = projection_matrix(point, normal, perspective=[0, 0, 2])
        >>> v = P @ [1, 2, 1, 1]
        >>> v / v[3]
        array([2., 4., 0., 1.])

        Perspective projections are the product of orthogonal and
        pseudo-perspective projections:

        >>> P0 = projection_matrix(point, normal)
        >>> P1 = projection_matrix(
        ...     point, normal, perspective=[0, 0, 2], pseudo=True
        ... )
        >>> is_same_transform(P, P0 @ P1)
        True

    """
    M = numpy.identity(4)
    point = numpy.asarray(point, dtype=numpy.float64)[:3]
    normal = unit_vector(numpy.asarray(normal)[:3])
    if perspective is not None:
        # perspective projection
        perspective = numpy.asarray(perspective, dtype=numpy.float64)[:3]
        M[0, 0] = M[1, 1] = M[2, 2] = numpy.dot(perspective - point, normal)
        M[:3, :3] -= numpy.outer(perspective, normal)
        if pseudo:
            # preserve relative depth
            M[:3, :3] -= numpy.outer(normal, normal)
            M[:3, 3] = numpy.dot(point, normal) * (perspective + normal)
        else:
            M[:3, 3] = numpy.dot(point, normal) * perspective
        M[3, :3] = -normal
        M[3, 3] = numpy.dot(perspective, normal)
    elif direction is not None:
        # parallel projection
        direction = numpy.asarray(direction, dtype=numpy.float64)[:3]
        scale = numpy.dot(direction, normal)
        if abs(scale) < _EPS:
            msg = 'normal and direction vectors are orthogonal'
            raise ValueError(msg)
        M[:3, :3] -= numpy.outer(direction, normal) / scale
        M[:3, 3] = direction * (numpy.dot(point, normal) / scale)
    else:
        # orthogonal projection
        M[:3, :3] -= numpy.outer(normal, normal)
        M[:3, 3] = numpy.dot(point, normal) * normal
    return M


def projection_from_matrix(
    matrix: ArrayLike, *, pseudo: bool = False
) -> tuple[
    NDArray[Any], NDArray[Any], NDArray[Any] | None, NDArray[Any] | None, bool
]:
    """Return projection plane and perspective point from projection matrix.

    Parameters:
        matrix:
            Homogeneous projection matrix.
        pseudo:
            Perspective projection preserves relative depth.
            Cannot be recovered from matrix.

    Returns:
        Tuple of point, normal, direction, perspective, and pseudo.
        Same as arguments for :py:func:`projection_matrix`

        - point: Any point on projection plane in homogeneous coordinates.
        - normal: Normal vector of projection plane.
        - direction: Direction vector of parallel projection.
          None for perspective projections.
        - perspective: Perspective point.
          None for parallel projections.
        - pseudo: Value of pseudo parameter.

    Examples:
        Orthogonal projections are recovered as parallel projections along
        the plane normal:

        >>> P = projection_matrix([0, 0, 1], [0, 0, 1])
        >>> point, normal, direction, perspective, pseudo = (
        ...     projection_from_matrix(P)
        ... )
        >>> round(float(point[2]), 4)
        1.0
        >>> abs(normal).round(4), abs(direction).round(4)
        (array([0., 0., 1.]), array([0., 0., 1.]))
        >>> perspective is None
        True

        The pseudo flag cannot be recovered from the matrix and must be
        specified:

        >>> P = projection_matrix(
        ...     [0, 0, 0], [0, 0, 1], perspective=[0, 0, 2], pseudo=True
        ... )
        >>> point, normal, direction, perspective, pseudo = (
        ...     projection_from_matrix(P, pseudo=True)
        ... )
        >>> numpy.allclose(perspective, [0, 0, 2])
        True
        >>> args = point, normal, direction, perspective, pseudo
        >>> is_same_transform(P, projection_matrix(*args))
        True

    """
    M = numpy.asarray(matrix, dtype=numpy.float64)
    M33 = M[:3, :3]
    w, V = numpy.linalg.eig(M)
    i = numpy.where(abs(numpy.real(w) - 1.0) < 1e-8)[0]
    if not pseudo and len(i) > 0:
        # point: any eigenvector corresponding to eigenvalue 1
        point = numpy.real(V[:, i[numpy.argmax(abs(numpy.real(V[3, i])))]])
        point /= point[3]
        # direction: unit eigenvector corresponding to eigenvalue 0
        w, V = numpy.linalg.eig(M33)
        i = numpy.where(abs(numpy.real(w)) < 1e-8)[0]
        if len(i) == 0:
            msg = 'no eigenvector corresponding to eigenvalue 0'
            raise ValueError(msg)
        direction = numpy.real(V[:, i[0]]).squeeze()
        direction /= vector_norm(direction)
        # normal: unit eigenvector of M33.T corresponding to eigenvalue 0
        w, V = numpy.linalg.eig(M33.T)
        i = numpy.where(abs(numpy.real(w)) < 1e-8)[0]
        if len(i) > 0:
            # parallel projection
            normal = numpy.real(V[:, i[0]]).squeeze()
            normal /= vector_norm(normal)
            return point, normal, direction, None, False
        # orthogonal projection, where normal equals direction vector
        return point, direction, None, None, False

    # perspective projection
    # M33 = d*I - outer(perspective, normal) [- outer(normal, normal)]
    normal = -M[3, :3]
    d = (numpy.trace(M33) + M[3, 3] + (1.0 if pseudo else 0.0)) / 3.0
    perspective = d * normal - numpy.dot(M33, normal)
    if pseudo:
        perspective -= normal
    point = numpy.ones(4)
    point[:3] = (M[3, 3] - d) * normal
    return point, normal, None, perspective, pseudo


def clip_matrix(  # noqa: PLR0917
    left: float,
    right: float,
    bottom: float,
    top: float,
    near: float,
    far: float,
    *,
    perspective: bool = False,
) -> NDArray[Any]:
    """Return matrix to obtain normalized device coordinates from frustum.

    Parameters:
        left, right:
            Frustum bounds along x axis.
        bottom, top:
            Frustum bounds along y axis.
        near, far:
            Frustum bounds along z axis.
        perspective:
            Frustum is truncated pyramid with perspective point at origin.

    Returns:
        Homogeneous clip matrix.

    Notes:
        Normalized device coordinates are in range [-1, 1] if coordinates are
        inside the frustum.

        If perspective is True the frustum is a truncated pyramid with the
        perspective point at origin and direction along z axis, otherwise an
        orthographic canonical view volume (a box).

        Homogeneous coordinates transformed by the perspective clip matrix
        need to be dehomogenized (divided by w coordinate).

    Examples:
        Map the corners of an orthographic box to [-1, 1]:

        >>> M = clip_matrix(-1, 1, -2, 2, 1, 10)
        >>> M @ [-1, -2, 1, 1]
        array([-1., -1., -1.,  1.])
        >>> M @ [1, 2, 10, 1]
        array([1., 1., 1., 1.])

        For a perspective frustum, the far face is larger by far/near:

        >>> M = clip_matrix(-1, 1, -2, 2, 1, 10, perspective=True)
        >>> v = M @ [-1, -2, 1, 1]
        >>> (v / v[3]).round(4)
        array([-1., -1., -1.,  1.])
        >>> v = M @ [10, 20, 10, 1]
        >>> (v / v[3]).round(4)
        array([1., 1., 1., 1.])

    """
    if left >= right or bottom >= top or near >= far:
        msg = 'invalid frustum'
        raise ValueError(msg)
    if perspective:
        if near <= _EPS:
            msg = 'invalid frustum: near must be positive'
            raise ValueError(msg)
        t = 2.0 * near
        M = [
            [t / (left - right), 0.0, (right + left) / (right - left), 0.0],
            [0.0, t / (bottom - top), (top + bottom) / (top - bottom), 0.0],
            [0.0, 0.0, (far + near) / (near - far), t * far / (far - near)],
            [0.0, 0.0, -1.0, 0.0],
        ]
    else:
        M = [
            [2.0 / (right - left), 0.0, 0.0, (right + left) / (left - right)],
            [0.0, 2.0 / (top - bottom), 0.0, (top + bottom) / (bottom - top)],
            [0.0, 0.0, 2.0 / (far - near), (far + near) / (near - far)],
            [0.0, 0.0, 0.0, 1.0],
        ]
    return numpy.array(M)


def shear_matrix(
    angle: float, direction: ArrayLike, point: ArrayLike, normal: ArrayLike
) -> NDArray[Any]:
    """Return matrix to shear by angle along direction vector on shear plane.

    Parameters:
        angle:
            Shear angle in radians.
        direction:
            Direction vector of shear. Must be orthogonal to normal.
        point:
            Any point on shear plane.
        normal:
            Normal vector of shear plane.

    Returns:
        Homogeneous shear matrix.

    Notes:
        A point P is transformed by the shear matrix into P" such that
        the vector P-P" is parallel to the direction vector and its extent is
        given by the angle of P-P'-P", where P' is the orthogonal projection
        of P onto the shear plane.

    Examples:
        Shear by 45 degrees along x on the xy plane.
        Points move along x in proportion to their distance from the plane:

        >>> S = shear_matrix(math.pi / 4, [1, 0, 0], [0, 0, 0], [0, 0, 1])
        >>> (S @ [1, 1, 2, 1]).round(4)
        array([3., 1., 2., 1.])

        Shearing preserves volume:

        >>> math.isclose(numpy.linalg.det(S), 1.0)
        True

    """
    normal = unit_vector(numpy.asarray(normal)[:3])
    direction = unit_vector(numpy.asarray(direction)[:3])
    if abs(numpy.dot(normal, direction)) > 1e-6:
        msg = 'direction and normal vectors are not orthogonal'
        raise ValueError(msg)
    angle = math.tan(angle)
    M = numpy.identity(4)
    M[:3, :3] += angle * numpy.outer(direction, normal)
    M[:3, 3] = -angle * numpy.dot(numpy.asarray(point)[:3], normal) * direction
    return M


def shear_from_matrix(
    matrix: ArrayLike,
) -> tuple[float, NDArray[Any], NDArray[Any], NDArray[Any]]:
    """Return shear angle, direction and plane from shear matrix.

    Parameters:
        matrix:
            Homogeneous shear matrix.

    Returns:
        Tuple of angle, direction, point, and normal.

        - angle: Shear angle in radians.
        - direction: Unit direction vector of shear.
        - point: Any point on shear plane in homogeneous coordinates.
        - normal: Unit normal vector of shear plane.

    Examples:
        >>> S = shear_matrix(math.pi / 4, [1, 0, 0], [0, 0, 0], [0, 0, 1])
        >>> angle, direction, point, normal = shear_from_matrix(S)
        >>> round(math.degrees(angle), 4)
        45.0
        >>> is_same_transform(S, shear_matrix(angle, direction, point, normal))
        True

    """
    M = numpy.asarray(matrix, dtype=numpy.float64)
    M33 = M[:3, :3]
    # normal: cross independent eigenvectors corresponding to the eigenvalue 1
    w, V = numpy.linalg.eig(M33)
    i = numpy.where(abs(numpy.real(w) - 1.0) < 1e-4)[0]
    if len(i) < 2:
        msg = f'no two linearly independent eigenvectors found {w}'
        raise ValueError(msg)
    U = numpy.real(V[:, i]).T
    lenorm = -1.0
    for i0, i1 in ((0, 1), (0, 2), (1, 2)):
        if i1 >= len(U):
            continue
        n = numpy.cross(U[i0], U[i1])
        nlen = float(vector_norm(n))
        if nlen > lenorm:
            lenorm = nlen
            normal = n
    normal /= lenorm
    # direction and angle
    direction = numpy.dot(M33 - numpy.identity(3), normal)
    angle = vector_norm(direction)
    if angle < _EPS:
        # no shear: any direction orthogonal to normal
        axis = numpy.zeros(3)
        axis[numpy.argmin(abs(normal))] = 1.0
        direction = unit_vector(numpy.cross(normal, axis))
    else:
        direction /= angle
    angle = math.atan(angle)
    # point: eigenvector corresponding to eigenvalue 1
    w, V = numpy.linalg.eig(M)
    i = numpy.where(abs(numpy.real(w) - 1.0) < 1e-8)[0]
    if len(i) == 0:
        msg = 'no eigenvector corresponding to eigenvalue 1'
        raise ValueError(msg)
    point = numpy.real(V[:, i[numpy.argmax(abs(numpy.real(V[3, i])))]])
    point /= point[3]
    return angle, direction, point, normal


def decompose_matrix(
    matrix: ArrayLike,
) -> tuple[NDArray[Any], list[float], list[float], NDArray[Any], NDArray[Any]]:
    """Return sequence of transformations from transformation matrix.

    Parameters:
        matrix:
            Non-degenerate homogeneous transformation matrix.

    Returns:
        Tuple of scale, shear, angles, translate, and perspective.

        - scale: Vector of 3 scaling factors.
        - shear: List of shear factors for x-y, x-z, y-z axes.
        - angles: List of Euler angles about static x, y, z axes.
        - translate: Translation vector along x, y, z axes.
        - perspective: Perspective partition of matrix.

    Raises:
        ValueError: Matrix is of wrong type or degenerate.

    Examples:
        >>> M = compose_matrix(
        ...     scale=[1, 2, 3], angles=[0.1, 0.2, 0.3], translate=[4, 5, 6]
        ... )
        >>> scale, shear, angles, translate, perspective = decompose_matrix(M)
        >>> scale.round(4), numpy.round(angles, 4), translate.round(4)
        (array([1., 2., 3.]), array([0.1, 0.2, 0.3]), array([4., 5., 6.]))
        >>> numpy.allclose(shear, 0)
        True

    """
    M = numpy.array(matrix, dtype=numpy.float64, copy=True).T
    if abs(M[3, 3]) < _EPS:
        msg = 'M[3, 3] is zero'
        raise ValueError(msg)
    M /= M[3, 3]
    P = M.copy()
    P[:, 3] = 0.0, 0.0, 0.0, 1.0
    if abs(numpy.linalg.det(P)) <= _EPS * numpy.prod(vector_norm(P, axis=1)):
        msg = 'matrix is singular'
        raise ValueError(msg)

    scale = numpy.zeros((3,))
    shear = [0.0, 0.0, 0.0]
    angles = [0.0, 0.0, 0.0]

    if any(abs(M[:3, 3]) > _EPS):
        perspective = numpy.dot(M[:, 3], numpy.linalg.inv(P.T))
        M[:, 3] = 0.0, 0.0, 0.0, 1.0
    else:
        perspective = numpy.array([0.0, 0.0, 0.0, 1.0])

    translate = M[3, :3].copy()
    M[3, :3] = 0.0

    row = M[:3, :3].copy()
    scale[0] = vector_norm(row[0])
    row[0] /= scale[0]
    shear[0] = numpy.dot(row[0], row[1])
    row[1] -= row[0] * shear[0]
    scale[1] = vector_norm(row[1])
    row[1] /= scale[1]
    shear[0] /= scale[1]
    shear[1] = numpy.dot(row[0], row[2])
    row[2] -= row[0] * shear[1]
    shear[2] = numpy.dot(row[1], row[2])
    row[2] -= row[1] * shear[2]
    scale[2] = vector_norm(row[2])
    row[2] /= scale[2]
    shear[1] /= scale[2]
    shear[2] /= scale[2]

    if numpy.dot(row[0], numpy.cross(row[1], row[2])) < 0:
        numpy.negative(scale, scale)
        numpy.negative(row, row)

    angles[1] = math.asin(max(-1.0, min(1.0, -row[0, 2])))
    if abs(math.cos(angles[1])) > _EPS:
        angles[0] = math.atan2(row[1, 2], row[2, 2])
        angles[2] = math.atan2(row[0, 1], row[0, 0])
    else:
        # angles[0] = math.atan2(row[1, 0], row[1, 1])
        angles[0] = math.atan2(-row[2, 1], row[1, 1])
        angles[2] = 0.0

    return scale, shear, angles, translate, perspective


def compose_matrix(
    scale: ArrayLike | None = None,
    shear: ArrayLike | None = None,
    angles: ArrayLike | None = None,
    translate: ArrayLike | None = None,
    perspective: ArrayLike | None = None,
) -> NDArray[Any]:
    """Return transformation matrix from sequence of transformations.

    This is the inverse of :py:func:`decompose_matrix`.

    Parameters:
        scale:
            Vector of 3 scaling factors.
        shear:
            List of shear factors for x-y, x-z, y-z axes.
        angles:
            List of Euler angles about static x, y, z axes.
        translate:
            Translation vector along x, y, z axes.
        perspective:
            Perspective partition of matrix.

    Returns:
        Homogeneous transformation matrix.

    Raises:
        ValueError: Composed matrix has zero M[3, 3].

    Examples:
        The transformations are applied in order scale, shear, rotate,
        translate, and perspective:

        >>> M = compose_matrix(
        ...     scale=[1, 2, 3], angles=[0.1, 0.2, 0.3], translate=[4, 5, 6]
        ... )
        >>> T = translation_matrix([4, 5, 6])
        >>> R = euler_matrix(0.1, 0.2, 0.3)
        >>> S = numpy.diag([1, 2, 3, 1])
        >>> numpy.allclose(M, T @ R @ S)
        True
        >>> is_same_transform(M, compose_matrix(*decompose_matrix(M)))
        True

    """
    M = numpy.identity(4)
    if perspective is not None:
        P = numpy.identity(4)
        P[3, :] = numpy.asarray(perspective)[:4]
        M = numpy.dot(M, P)
    if translate is not None:
        T = numpy.identity(4)
        T[:3, 3] = numpy.asarray(translate)[:3]
        M = numpy.dot(M, T)
    if angles is not None:
        angles = numpy.asarray(angles)
        R = euler_matrix(angles[0], angles[1], angles[2], 'sxyz')
        M = numpy.dot(M, R)
    if shear is not None:
        shear = numpy.asarray(shear)
        Z = numpy.identity(4)
        Z[1, 2] = shear[2]
        Z[0, 2] = shear[1]
        Z[0, 1] = shear[0]
        M = numpy.dot(M, Z)
    if scale is not None:
        scale = numpy.asarray(scale)
        S = numpy.identity(4)
        S[0, 0] = scale[0]
        S[1, 1] = scale[1]
        S[2, 2] = scale[2]
        M = numpy.dot(M, S)
    if abs(M[3, 3]) < _EPS:
        msg = 'M[3, 3] is zero'
        raise ValueError(msg)
    M /= M[3, 3]
    return M


def orthogonalization_matrix(
    lengths: ArrayLike, angles: ArrayLike
) -> NDArray[Any]:
    """Return orthogonalization matrix for crystallographic cell coordinates.

    The de-orthogonalization matrix is the inverse.

    Parameters:
        lengths:
            Lengths of cell vectors a, b, and c.
        angles:
            Angles alpha, beta, and gamma between cell vectors in degrees.

    Returns:
        Homogeneous orthogonalization matrix.

    Examples:
        The columns of the matrix are the cell vectors a, b, and c in
        Cartesian coordinates. For a cubic cell, the matrix scales by the
        cell length:

        >>> O = orthogonalization_matrix([10, 10, 10], [90, 90, 90])
        >>> O.round(4)
        array([[10.,  0.,  0.,  0.],
               [ 0., 10.,  0.,  0.],
               [ 0.,  0., 10.,  0.],
               [ 0.,  0.,  0.,  1.]])

        For a triclinic cell, the lengths of and angles between the cell
        vectors match the cell parameters:

        >>> O = orthogonalization_matrix([9.8, 12.0, 15.5], [87.2, 80.7, 69.7])
        >>> abc = O[:3, :3]
        >>> vector_norm(abc, axis=0).round(4)
        array([ 9.8, 12. , 15.5])
        >>> bca, cab = abc[:, [1, 2, 0]], abc[:, [2, 0, 1]]
        >>> numpy.degrees(angle_between_vectors(bca, cab)).round(4)
        array([87.2, 80.7, 69.7])

        Convert fractional to Cartesian coordinates and back:

        >>> xyz = O @ [0.5, 0.5, 0.5, 1]
        >>> numpy.allclose(inverse_matrix(O) @ xyz, [0.5, 0.5, 0.5, 1])
        True

    """
    a, b, c = numpy.asarray(lengths)
    angles = numpy.radians(angles)
    sina, sinb, _ = numpy.sin(angles)
    cosa, cosb, cosg = numpy.cos(angles)
    co = (cosa * cosb - cosg) / (sina * sinb)
    if not abs(co) < 1.0:
        msg = 'invalid cell geometry'
        raise ValueError(msg)
    return numpy.array(
        [
            [a * sinb * math.sqrt(1.0 - co * co), 0.0, 0.0, 0.0],
            [-a * sinb * co, b * sina, 0.0, 0.0],
            [a * cosb, b * cosa, c, 0.0],
            [0.0, 0.0, 0.0, 1.0],
        ]
    )


def affine_matrix_from_points(
    v0: ArrayLike,
    v1: ArrayLike,
    *,
    shear: bool = True,
    scale: bool = True,
    usesvd: bool = True,
) -> NDArray[Any]:
    """Return affine transform matrix to register two point sets.

    Parameters:
        v0:
            Source point set of shape (ndims, -1).
        v1:
            Target point set of same shape as v0.
        shear:
            Return affine transformation matrix.
            If False, return similarity or Euclidean transformation matrix.
        scale:
            Similarity transformation matrix includes uniform scaling.
        usesvd:
            Use SVD based algorithm for rigid transformation.
            If False and ndims is 3, use quaternion based algorithm.

    Returns:
        Homogeneous transformation matrix of shape (ndims+1, ndims+1).

    Notes:
        v0 and v1 are shape (ndims, -1) arrays of at least ndims
        non-homogeneous coordinates, where ndims is the dimensionality of
        the coordinate space.

        If shear is False, a similarity transformation matrix is returned,
        which performs rotation, translation, and uniform scaling.
        If also scale is False, a rigid/Euclidean transformation matrix
        is returned.

        Affine transformation matrices are calculated with the algorithm by
        Hartley and Zisserman [15].
        Similarity and Euclidean transformation matrices are calculated by
        minimizing the sum of squared deviations, using the SVD based
        algorithm by Kabsch [8] if usesvd is True. Otherwise, and if
        ndims is 3, the quaternion based algorithm by Horn [9] is used,
        which is slower when using this Python implementation.

    Examples:
        Register the corners of a unit square to a square rotated by 90
        degrees, scaled by 2, and translated by [1, 1]:

        >>> v0 = [[0, 1, 0, 1], [0, 0, 1, 1]]
        >>> v1 = [[1, 1, -1, -1], [1, 3, 1, 3]]
        >>> M = affine_matrix_from_points(v0, v1)
        >>> numpy.allclose(M, [[0, -2, 1], [2, 0, 1], [0, 0, 1]])
        True

        The best rigid transformation, without scaling, maps the centroids:

        >>> M = affine_matrix_from_points(v0, v1, shear=False, scale=False)
        >>> numpy.allclose(M, [[0, -1, 0.5], [1, 0, 1.5], [0, 0, 1]])
        True

        See :py:func:`superimposition_matrix` for more examples.

    """
    v0 = numpy.array(v0, dtype=numpy.float64, copy=True)
    v1 = numpy.array(v1, dtype=numpy.float64, copy=True)

    ndims = v0.shape[0]
    if ndims < 2 or v0.shape[1] < ndims or v0.shape != v1.shape:
        msg = 'input arrays are of wrong shape or type'
        raise ValueError(msg)

    # move centroids to origin
    t0 = -numpy.mean(v0, axis=1)
    M0 = numpy.identity(ndims + 1)
    M0[:ndims, ndims] = t0
    v0 += t0.reshape(ndims, 1)
    t1 = -numpy.mean(v1, axis=1)
    M1 = numpy.identity(ndims + 1)
    M1[:ndims, ndims] = t1
    v1 += t1.reshape(ndims, 1)

    if shear:
        # Affine transformation
        A = numpy.concatenate((v0, v1), axis=0)
        _, _, vh = numpy.linalg.svd(A.T)
        vh = vh[:ndims].T
        B = vh[:ndims]
        C = vh[ndims : 2 * ndims]
        t = numpy.dot(C, numpy.linalg.pinv(B))
        t = numpy.concatenate((t, numpy.zeros((ndims, 1))), axis=1)
        M: NDArray[Any] = numpy.vstack((t, ((0.0,) * ndims) + (1.0,)))
    elif usesvd or ndims != 3:
        # Rigid transformation via SVD of covariance matrix
        u, _, vh = numpy.linalg.svd(numpy.dot(v1, v0.T))
        # rotation matrix from SVD orthonormal bases
        R = numpy.dot(u, vh)
        if numpy.linalg.det(R) < 0.0:
            # R does not constitute right handed system
            R -= numpy.outer(u[:, ndims - 1], vh[ndims - 1, :] * 2.0)
        # homogeneous transformation matrix
        M = numpy.identity(ndims + 1)
        M[:ndims, :ndims] = R
    else:
        # Rigid transformation matrix via quaternion
        # compute symmetric matrix N
        xx, yy, zz = numpy.sum(v0 * v1, axis=1)
        xy, yz, zx = numpy.sum(v0 * numpy.roll(v1, -1, axis=0), axis=1)
        xz, yx, zy = numpy.sum(v0 * numpy.roll(v1, -2, axis=0), axis=1)
        N = [
            [xx + yy + zz, 0.0, 0.0, 0.0],
            [yz - zy, xx - yy - zz, 0.0, 0.0],
            [zx - xz, xy + yx, yy - xx - zz, 0.0],
            [xy - yx, zx + xz, yz + zy, zz - xx - yy],
        ]
        # quaternion: eigenvector corresponding to most positive eigenvalue
        w, V = numpy.linalg.eigh(N)
        q = V[:, numpy.argmax(w)]
        q /= vector_norm(q)  # unit quaternion
        # homogeneous transformation matrix
        M = quaternion_matrix(q)

    if scale and not shear:
        # similarity transformation: scale is ratio of RMS deviations
        v0 *= v0
        v1 *= v1
        M[:ndims, :ndims] *= math.sqrt(numpy.sum(v1) / numpy.sum(v0))

    # move centroids back
    M = numpy.dot(numpy.linalg.inv(M1), numpy.dot(M, M0))
    M /= M[ndims, ndims]
    return M


def superimposition_matrix(
    v0: ArrayLike,
    v1: ArrayLike,
    *,
    scale: bool = False,
    usesvd: bool = True,
) -> NDArray[Any]:
    """Return matrix to transform given 3D point set into second point set.

    Parameters:
        v0:
            Source point set of shape (3, -1) or (4, -1) of at least 3 points.
        v1:
            Target point set of same shape as v0.
        scale:
            Transformation matrix includes uniform scaling.
        usesvd:
            Use SVD based algorithm.
            If False, use quaternion based algorithm.

    Returns:
        Homogeneous similarity or Euclidean transformation matrix.

    Notes:
        The parameters scale and usesvd are explained in the more general
        :py:func:`affine_matrix_from_points` function.

    Examples:
        Recover a rotation, scaling, and translation from four points given
        as columns. Homogeneous coordinates are accepted:

        >>> v0 = [[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [1, 1, 1, 1]]
        >>> M0 = concatenate_matrices(
        ...     translation_matrix([1, 2, 3]),
        ...     rotation_matrix(0.5, [1, 1, 0]),
        ...     scale_matrix(2),
        ... )
        >>> v1 = M0 @ v0
        >>> numpy.allclose(superimposition_matrix(v0, v1, scale=True), M0)
        True

        Without scaling, the result is the best rigid transformation.
        Recover a rotation and translation using either the SVD or the
        quaternion based algorithm:

        >>> M0 = concatenate_matrices(
        ...     translation_matrix([1, 2, 3]), rotation_matrix(0.5, [1, 1, 0])
        ... )
        >>> v1 = M0 @ v0
        >>> numpy.allclose(superimposition_matrix(v0, v1), M0)
        True
        >>> numpy.allclose(superimposition_matrix(v0, v1, usesvd=False), M0)
        True

    """
    v0 = numpy.asarray(v0, dtype=numpy.float64)
    v1 = numpy.asarray(v1, dtype=numpy.float64)
    if (
        v0.shape != v1.shape
        or v0.ndim != 2
        or v0.shape[0] not in (3, 4)
        or v0.shape[1] < 3
    ):
        msg = 'invalid input shapes'
        raise ValueError(msg)
    return affine_matrix_from_points(
        v0[:3], v1[:3], shear=False, scale=scale, usesvd=usesvd
    )


def euler_matrix(
    ai: float, aj: float, ak: float, axes: str | Sequence[int] = 'sxyz'
) -> NDArray[Any]:
    """Return homogeneous rotation matrix from Euler angles and axis sequence.

    Parameters:
        ai, aj, ak:
            Euler angles about first, second, and third axis.
            Roll, pitch and yaw angles.
        axes:
            One of 24 axis sequences as string or encoded tuple.

    Returns:
        Homogeneous rotation matrix.

    Examples:
        Static axes 'sxyz' rotate about the fixed x axis first, then y,
        then z. The matrices are applied right to left:

        >>> Rx = rotation_matrix(0.1, [1, 0, 0])
        >>> Ry = rotation_matrix(0.2, [0, 1, 0])
        >>> Rz = rotation_matrix(0.3, [0, 0, 1])
        >>> numpy.allclose(euler_matrix(0.1, 0.2, 0.3, 'sxyz'), Rz @ Ry @ Rx)
        True

        Rotating axes 'rzyx' rotate about z first, then about the new y
        and x. This is the same as static 'sxyz' with angles in reverse
        order:

        >>> numpy.allclose(euler_matrix(0.3, 0.2, 0.1, 'rzyx'), Rz @ Ry @ Rx)
        True

        Axes may also be specified as encoded tuple:

        >>> M = euler_matrix(0.1, 0.2, 0.3, (0, 0, 0, 0))
        >>> numpy.allclose(M, Rz @ Ry @ Rx)
        True

    """
    firstaxis, parity, repetition, frame = _axes2tuple(axes)

    i = firstaxis
    j = _NEXT_AXIS[i + parity]
    k = _NEXT_AXIS[i - parity + 1]

    if frame:
        ai, ak = ak, ai
    if parity:
        ai, aj, ak = -ai, -aj, -ak

    si, sj, sk = math.sin(ai), math.sin(aj), math.sin(ak)
    ci, cj, ck = math.cos(ai), math.cos(aj), math.cos(ak)
    cc, cs = ci * ck, ci * sk
    sc, ss = si * ck, si * sk

    M = numpy.identity(4)
    if repetition:
        M[i, i] = cj
        M[i, j] = sj * si
        M[i, k] = sj * ci
        M[j, i] = sj * sk
        M[j, j] = -cj * ss + cc
        M[j, k] = -cj * cs - sc
        M[k, i] = -sj * ck
        M[k, j] = cj * sc + cs
        M[k, k] = cj * cc - ss
    else:
        M[i, i] = cj * ck
        M[i, j] = sj * sc - cs
        M[i, k] = sj * cc + ss
        M[j, i] = cj * sk
        M[j, j] = sj * ss + cc
        M[j, k] = sj * cs - sc
        M[k, i] = -sj
        M[k, j] = cj * si
        M[k, k] = cj * ci
    return M


def euler_from_matrix(
    matrix: ArrayLike, axes: str | Sequence[int] = 'sxyz'
) -> tuple[float, float, float]:
    """Return Euler angles from rotation matrix for specified axis sequence.

    Parameters:
        matrix:
            Rotation matrix.
        axes:
            One of 24 axis sequences as string or encoded tuple.

    Returns:
        Euler angles about first, second, and third axis.

    Examples:
        >>> R = euler_matrix(0.1, 0.2, 0.3, 'sxyz')
        >>> numpy.round(euler_from_matrix(R, 'sxyz'), 4)
        array([0.1, 0.2, 0.3])

        Many Euler angle triplets describe the same matrix.
        The returned triplet may differ from the one used to create the
        matrix:

        >>> R = euler_matrix(0.1, 2.0, 0.3, 'sxyz')
        >>> angles = euler_from_matrix(R, 'sxyz')
        >>> numpy.round(angles, 4)
        array([-3.0416,  1.1416, -2.8416])
        >>> numpy.allclose(euler_matrix(*angles, axes='sxyz'), R)
        True

        At gimbal lock (second angle pi/2), the first and third rotation
        axes align. Only the difference of the first and third angle can be
        recovered:

        >>> R = euler_matrix(0.1, math.pi / 2, 0.3, 'sxyz')
        >>> numpy.round(euler_from_matrix(R, 'sxyz'), 4)
        array([-0.2   ,  1.5708,  0.    ])

    """
    firstaxis, parity, repetition, frame = _axes2tuple(axes)

    i = firstaxis
    j = _NEXT_AXIS[i + parity]
    k = _NEXT_AXIS[i - parity + 1]

    M = numpy.asarray(matrix, dtype=numpy.float64)[:3, :3]
    if repetition:
        sy = math.sqrt(M[i, j] * M[i, j] + M[i, k] * M[i, k])
        if sy > _EPS:
            ax = math.atan2(M[i, j], M[i, k])
            ay = math.atan2(sy, M[i, i])
            az = math.atan2(M[j, i], -M[k, i])
        else:
            ax = math.atan2(-M[j, k], M[j, j])
            ay = math.atan2(sy, M[i, i])
            az = 0.0
    else:
        cy = math.sqrt(M[i, i] * M[i, i] + M[j, i] * M[j, i])
        if cy > _EPS:
            ax = math.atan2(M[k, j], M[k, k])
            ay = math.atan2(-M[k, i], cy)
            az = math.atan2(M[j, i], M[i, i])
        else:
            ax = math.atan2(-M[j, k], M[j, j])
            ay = math.atan2(-M[k, i], cy)
            az = 0.0

    if parity:
        ax, ay, az = -ax, -ay, -az
    if frame:
        ax, az = az, ax
    return ax, ay, az


def euler_from_quaternion(
    quaternion: ArrayLike, axes: str | Sequence[int] = 'sxyz'
) -> tuple[float, float, float]:
    """Return Euler angles from quaternion for specified axis sequence.

    Parameters:
        quaternion:
            Quaternion as [w, x, y, z].
        axes:
            One of 24 axis sequences as string or encoded tuple.

    Returns:
        Euler angles about first, second, and third axis.

    Examples:
        >>> q = quaternion_about_axis(0.123, [1, 0, 0])
        >>> numpy.allclose(euler_from_quaternion(q), [0.123, 0, 0])
        True

    """
    return euler_from_matrix(quaternion_matrix(quaternion), axes)


def quaternion_from_euler(
    ai: float, aj: float, ak: float, axes: str | Sequence[int] = 'sxyz'
) -> NDArray[Any]:
    """Return quaternion from Euler angles and axis sequence.

    Parameters:
        ai, aj, ak:
            Euler angles about first, second, and third axis.
        axes:
            One of 24 axis sequences as string or encoded tuple.

    Returns:
        Quaternion as [w, x, y, z].

    Examples:
        >>> q = quaternion_from_euler(0.1, 0.2, 0.3, 'sxyz')
        >>> q.round(4)
        array([0.9833, 0.0343, 0.106 , 0.1436])
        >>> numpy.allclose(quaternion_matrix(q), euler_matrix(0.1, 0.2, 0.3))
        True

    """
    firstaxis, parity, repetition, frame = _axes2tuple(axes)

    i = firstaxis + 1
    j = _NEXT_AXIS[i + parity - 1] + 1
    k = _NEXT_AXIS[i - parity] + 1

    if frame:
        ai, ak = ak, ai
    if parity:
        aj = -aj

    ai /= 2.0
    aj /= 2.0
    ak /= 2.0
    ci = math.cos(ai)
    si = math.sin(ai)
    cj = math.cos(aj)
    sj = math.sin(aj)
    ck = math.cos(ak)
    sk = math.sin(ak)
    cc = ci * ck
    cs = ci * sk
    sc = si * ck
    ss = si * sk

    q = numpy.empty((4,))
    if repetition:
        q[0] = cj * (cc - ss)
        q[i] = cj * (cs + sc)
        q[j] = sj * (cc + ss)
        q[k] = sj * (cs - sc)
    else:
        q[0] = cj * cc + sj * ss
        q[i] = cj * sc - sj * cs
        q[j] = cj * ss + sj * cc
        q[k] = cj * cs - sj * sc
    if parity:
        q[j] *= -1.0

    return q


def quaternion_about_axis(angle: float, axis: ArrayLike) -> NDArray[Any]:
    """Return quaternion for rotation about axis.

    Parameters:
        angle:
            Rotation angle in radians.
        axis:
            Direction vector of rotation axis.

    Returns:
        Unit quaternion as [w, x, y, z].

    Examples:
        The quaternion is [cos(angle/2), sin(angle/2) * axis / norm(axis)]:

        >>> quaternion_about_axis(math.pi / 2, [0, 0, 2]).round(4)
        array([0.7071, 0.    , 0.    , 0.7071])

    """
    axis = numpy.asarray(axis)
    q = numpy.array([0.0, axis[0], axis[1], axis[2]])
    qlen = vector_norm(q)
    if qlen > _EPS:
        q *= math.sin(angle / 2.0) / qlen
    q[0] = math.cos(angle / 2.0)
    return q


def quaternion_matrix(quaternion: ArrayLike) -> NDArray[Any]:
    """Return homogeneous rotation matrix from quaternion.

    Parameters:
        quaternion:
            Quaternion as [w, x, y, z]. Need not be normalized.

    Returns:
        Homogeneous rotation matrix.

    Examples:
        >>> q = quaternion_about_axis(0.123, [1, 0, 0])
        >>> numpy.allclose(
        ...     quaternion_matrix(q), rotation_matrix(0.123, [1, 0, 0])
        ... )
        True

        The quaternion [0, 1, 0, 0] rotates by 180 degrees about the x axis:

        >>> quaternion_matrix([0, 1, 0, 0])
        array([[ 1.,  0.,  0.,  0.],
               [ 0., -1.,  0.,  0.],
               [ 0.,  0., -1.,  0.],
               [ 0.,  0.,  0.,  1.]])

        The quaternion is normalized, and q and -q describe the same
        rotation:

        >>> numpy.allclose(quaternion_matrix(-2 * q), quaternion_matrix(q))
        True

    """
    q = numpy.array(quaternion, dtype=numpy.float64, copy=True)
    n = numpy.dot(q, q)
    if n < _EPS:
        return numpy.identity(4)
    q *= math.sqrt(2.0 / n)
    q = numpy.outer(q, q)
    return numpy.array(
        [
            [
                1.0 - q[2, 2] - q[3, 3],
                q[1, 2] - q[3, 0],
                q[1, 3] + q[2, 0],
                0.0,
            ],
            [
                q[1, 2] + q[3, 0],
                1.0 - q[1, 1] - q[3, 3],
                q[2, 3] - q[1, 0],
                0.0,
            ],
            [
                q[1, 3] - q[2, 0],
                q[2, 3] + q[1, 0],
                1.0 - q[1, 1] - q[2, 2],
                0.0,
            ],
            [0.0, 0.0, 0.0, 1.0],
        ]
    )


def quaternion_from_matrix(
    matrix: ArrayLike, *, isprecise: bool = False
) -> NDArray[Any]:
    """Return quaternion from rotation matrix.

    Parameters:
        matrix:
            Homogeneous or 3x3 rotation matrix.
        isprecise:
            Matrix is precise rotation matrix. Use faster algorithm.

    Returns:
        Unit quaternion as [w, x, y, z] with non-negative real part.

    Notes:
        If isprecise is True, the input matrix is assumed to be a precise
        rotation matrix and a faster algorithm is used.
        Otherwise, the quaternion of the rotation closest to the matrix is
        returned, which is more robust for matrices with rounding errors.

    Examples:
        >>> R = rotation_matrix(0.123, [1, 0, 0])
        >>> q = quaternion_about_axis(0.123, [1, 0, 0])
        >>> numpy.allclose(quaternion_from_matrix(R), q)
        True
        >>> numpy.allclose(quaternion_from_matrix(R, isprecise=True), q)
        True

        For a matrix with elements rounded to three decimals, the returned
        unit quaternion describes a rotation close to the matrix:

        >>> R = [
        ...     [-0.545, 0.797, 0.260],
        ...     [0.733, 0.603, -0.313],
        ...     [-0.407, 0.021, -0.913],
        ... ]
        >>> q = quaternion_from_matrix(R)
        >>> q.round(4)
        array([ 0.1907,  0.4374,  0.8748, -0.0836])
        >>> math.isclose(vector_norm(q), 1.0)
        True
        >>> numpy.allclose(quaternion_matrix(q)[:3, :3], R, atol=1e-3)
        True

    """
    M = numpy.asarray(matrix, dtype=numpy.float64)[:4, :4]
    if isprecise:
        if M.shape == (3, 3):
            M33 = M
            M = numpy.identity(4)
            M[:3, :3] = M33
        q = numpy.empty((4,))
        t = numpy.trace(M)
        if t > M[3, 3]:
            q[0] = t
            q[3] = M[1, 0] - M[0, 1]
            q[2] = M[0, 2] - M[2, 0]
            q[1] = M[2, 1] - M[1, 2]
        else:
            i, j, k = 0, 1, 2
            if M[1, 1] > M[0, 0]:
                i, j, k = 1, 2, 0
            if M[2, 2] > M[i, i]:
                i, j, k = 2, 0, 1
            t = M[i, i] - (M[j, j] + M[k, k]) + M[3, 3]
            q[i] = t
            q[j] = M[i, j] + M[j, i]
            q[k] = M[k, i] + M[i, k]
            q[3] = M[k, j] - M[j, k]
            q = q[[3, 0, 1, 2]]
        q *= 0.5 / math.sqrt(t * M[3, 3])
    else:
        m00 = M[0, 0]
        m01 = M[0, 1]
        m02 = M[0, 2]
        m10 = M[1, 0]
        m11 = M[1, 1]
        m12 = M[1, 2]
        m20 = M[2, 0]
        m21 = M[2, 1]
        m22 = M[2, 2]
        # symmetric matrix K
        K = numpy.array(
            [
                [m00 - m11 - m22, 0.0, 0.0, 0.0],
                [m01 + m10, m11 - m00 - m22, 0.0, 0.0],
                [m02 + m20, m12 + m21, m22 - m00 - m11, 0.0],
                [m21 - m12, m02 - m20, m10 - m01, m00 + m11 + m22],
            ]
        )
        K /= 3.0
        # quaternion is eigenvector of K that corresponds to largest eigenvalue
        w, V = numpy.linalg.eigh(K)
        q = V[[3, 0, 1, 2], numpy.argmax(w)]
    if q[0] < 0.0:
        numpy.negative(q, q)
    return q


def quaternion_multiply(
    quaternion1: ArrayLike, quaternion0: ArrayLike
) -> NDArray[Any]:
    """Return product of two quaternions, quaternion1 * quaternion0.

    Parameters:
        quaternion1:
            Left quaternion as [w, x, y, z].
        quaternion0:
            Right quaternion as [w, x, y, z].

    Returns:
        Quaternion product as [w, x, y, z].

    Examples:
        >>> quaternion_multiply([4, 1, -2, 3], [8, -5, 6, 7])
        array([ 28., -44., -14.,  48.])

        The product of rotation quaternions applies quaternion0 first,
        like the product of the corresponding matrices:

        >>> qx = quaternion_about_axis(math.pi / 2, [1, 0, 0])
        >>> qz = quaternion_about_axis(math.pi / 2, [0, 0, 1])
        >>> numpy.allclose(
        ...     quaternion_matrix(quaternion_multiply(qz, qx)),
        ...     quaternion_matrix(qz) @ quaternion_matrix(qx),
        ... )
        True

    """
    w0, x0, y0, z0 = numpy.asarray(quaternion0)
    w1, x1, y1, z1 = numpy.asarray(quaternion1)
    return numpy.array(
        [
            -x1 * x0 - y1 * y0 - z1 * z0 + w1 * w0,
            x1 * w0 + y1 * z0 - z1 * y0 + w1 * x0,
            -x1 * z0 + y1 * w0 + z1 * x0 + w1 * y0,
            x1 * y0 - y1 * x0 + z1 * w0 + w1 * z0,
        ],
        dtype=numpy.float64,
    )


def quaternion_conjugate(quaternion: ArrayLike) -> NDArray[Any]:
    """Return conjugate of quaternion.

    Parameters:
        quaternion:
            Quaternion as [w, x, y, z].

    Returns:
        Conjugate quaternion as [w, -x, -y, -z].

    Examples:
        >>> quaternion_conjugate([1, 2, 3, 4])
        array([ 1., -2., -3., -4.])

    """
    q = numpy.array(quaternion, dtype=numpy.float64, copy=True)
    numpy.negative(q[1:], q[1:])
    return q


def quaternion_inverse(quaternion: ArrayLike) -> NDArray[Any]:
    """Return inverse of quaternion.

    Parameters:
        quaternion:
            Quaternion as [w, x, y, z].

    Returns:
        Inverse quaternion as [w, x, y, z].

    Examples:
        The inverse is the conjugate divided by the squared norm:

        >>> q = [1, 2, 3, 4]
        >>> qi = quaternion_inverse(q)
        >>> numpy.allclose(qi, quaternion_conjugate(q) / 30)
        True
        >>> numpy.allclose(quaternion_multiply(q, qi), [1, 0, 0, 0])
        True

        Rotate vector [1, 0, 0] by q * v * q^-1, where v = [0, 1, 0, 0]:

        >>> q = quaternion_about_axis(math.pi / 2, [0, 0, 1])
        >>> qv = quaternion_multiply(q, [0, 1, 0, 0])
        >>> quaternion_multiply(qv, quaternion_inverse(q)).round(4)
        array([0., 0., 1., 0.])

    """
    q = numpy.array(quaternion, dtype=numpy.float64, copy=True)
    numpy.negative(q[1:], q[1:])
    q /= numpy.dot(q, q)
    return q


def quaternion_real(quaternion: ArrayLike) -> float:
    """Return real part of quaternion.

    Parameters:
        quaternion:
            Quaternion as [w, x, y, z].

    Returns:
        Real part w.

    Examples:
        >>> quaternion_real([3, 0, 1, 2])
        3.0

    """
    return float(numpy.asarray(quaternion)[0])


def quaternion_imag(quaternion: ArrayLike) -> NDArray[Any]:
    """Return imaginary part of quaternion.

    Parameters:
        quaternion:
            Quaternion as [w, x, y, z].

    Returns:
        Imaginary part [x, y, z].

    Examples:
        >>> quaternion_imag([3, 0, 1, 2])
        array([0., 1., 2.])

    """
    return numpy.array(
        numpy.asarray(quaternion)[1:4], dtype=numpy.float64, copy=True
    )


def quaternion_slerp(
    quat0: ArrayLike,
    quat1: ArrayLike,
    fraction: float,
    spin: int = 0,
    *,
    shortestpath: bool = True,
) -> NDArray[Any]:
    """Return spherical linear interpolation between two quaternions.

    Parameters:
        quat0:
            Start quaternion as [w, x, y, z].
        quat1:
            End quaternion as [w, x, y, z].
        fraction:
            Interpolation fraction. 0 returns quat0, 1 returns quat1.
        spin:
            Number of extra half rotations.
        shortestpath:
            Interpolate along shortest path.

    Returns:
        Interpolated unit quaternion as [w, x, y, z].

    Examples:
        Halfway between no rotation and 90 degrees about z is 45 degrees
        about z:

        >>> q0 = [1, 0, 0, 0]
        >>> q1 = quaternion_about_axis(math.pi / 2, [0, 0, 1])
        >>> q = quaternion_slerp(q0, q1, 0.5)
        >>> numpy.allclose(q, quaternion_about_axis(math.pi / 4, [0, 0, 1]))
        True

        If shortestpath is True, q1 and -q1 interpolate along the same path:

        >>> numpy.allclose(quaternion_slerp(q0, -q1, 0.5), q)
        True

    """
    q0 = unit_vector(numpy.asarray(quat0)[:4])
    q1 = unit_vector(numpy.asarray(quat1)[:4])
    if fraction == 0.0:
        return q0
    if fraction == 1.0:
        return q1
    d = numpy.dot(q0, q1)
    if abs(abs(d) - 1.0) < _EPS:
        return q0
    if shortestpath and d < 0.0:
        # invert rotation
        d = -d
        numpy.negative(q1, q1)
    angle = math.acos(min(1.0, d)) + spin * math.pi
    if abs(angle) < _EPS:
        return q0
    isin = 1.0 / math.sin(angle)
    q0 *= math.sin((1.0 - fraction) * angle) * isin
    q1 *= math.sin(fraction * angle) * isin
    q0 += q1
    return q0


def random_quaternion(rand: ArrayLike | None = None) -> NDArray[Any]:
    """Return uniform random unit quaternion.

    Parameters:
        rand:
            Three independent random variables.
            Uniformly distributed between 0 and 1.
            If None, random variables are generated.

    Returns:
        Unit quaternion as [w, x, y, z].

    Examples:
        >>> q = random_quaternion()
        >>> q.shape, math.isclose(vector_norm(q), 1.0)
        ((4,), True)

        Pass random variables for reproducible results:

        >>> random_quaternion([0.5, 0.25, 0.125]).round(4)
        array([0.5   , 0.7071, 0.    , 0.5   ])

    """
    if rand is None:
        rand = RNG.random(3)
    else:
        rand = numpy.asarray(rand)
        if len(rand) < 3:
            msg = 'rand must contain three random numbers'
            raise ValueError(msg)
    r1 = numpy.sqrt(1.0 - rand[0])
    r2 = numpy.sqrt(rand[0])
    pi2 = math.pi * 2.0
    t1 = pi2 * rand[1]
    t2 = pi2 * rand[2]
    return numpy.array(
        [
            numpy.cos(t2) * r2,
            numpy.sin(t1) * r1,
            numpy.cos(t1) * r1,
            numpy.sin(t2) * r2,
        ]
    )


def random_rotation_matrix(rand: ArrayLike | None = None) -> NDArray[Any]:
    """Return uniform random rotation matrix.

    Parameters:
        rand:
            Three independent random variables.
            Uniformly distributed between 0 and 1.
            If None, random variables are generated.

    Returns:
        Homogeneous rotation matrix.

    Examples:
        >>> R = random_rotation_matrix()
        >>> numpy.allclose(R @ R.T, numpy.identity(4))
        True
        >>> math.isclose(numpy.linalg.det(R), 1.0)
        True

    """
    return quaternion_matrix(random_quaternion(rand))


class Arcball:
    """Virtual trackball control.

    An arcball is a 3D rotation control modeled as a virtual trackball.
    Dragging points on or around its sphere determines a rotation axis and
    angle, allowing smooth and intuitive object or camera rotation

    Examples:
        Place a trackball in the center of a 640x640 window and drag the
        mouse from the center to the right. The rotation is counterclockwise
        about the y axis by twice the arc angle between the points on the
        sphere:

        >>> ball = Arcball()
        >>> ball.place([320, 320], 320)
        >>> ball.down([320, 320])
        >>> ball.drag([400, 320])
        >>> angle, direction, point = rotation_from_matrix(ball.matrix())
        >>> abs(direction).round(4)
        array([0., 1., 0.])
        >>> round(math.degrees(angle * direction[1]), 4)
        28.955

        Constrain rotations to the axis whose arc is nearest to the
        mouse-down position. Dragging up rotates clockwise about the x axis:

        >>> ball = Arcball()
        >>> ball.place([320, 320], 320)
        >>> ball.setaxes([1, 0, 0], [0, 1, 0])
        >>> ball.constrain = True
        >>> ball.down([320, 400])
        >>> ball.drag([380, 300])
        >>> angle, direction, point = rotation_from_matrix(ball.matrix())
        >>> abs(direction).round(4)
        array([1., 0., 0.])
        >>> round(math.degrees(angle * direction[0]), 4)
        -36.2512

        Continue the rotation in the direction of the last drag:

        >>> ball.next()
        >>> angle, direction, point = rotation_from_matrix(ball.matrix())
        >>> round(math.degrees(angle * direction[0]), 4)
        -72.5025

    """

    def __init__(self, initial: ArrayLike | None = None) -> None:
        """Initialize virtual trackball control.

        Parameters:
            initial:
                Initial orientation as quaternion or rotation matrix.

        """
        self._axis: ArrayLike | None = None
        self._axes: list[NDArray[Any]] | None = None
        self._radius = 1.0
        self._center = [0.0, 0.0]
        self._vdown = numpy.array([0.0, 0.0, 1.0])
        self._constrain = False
        self._qdown: NDArray[Any]
        if initial is None:
            self._qdown = numpy.array([1.0, 0.0, 0.0, 0.0])
        else:
            initial = numpy.array(initial, dtype=numpy.float64)
            if initial.shape == (4, 4):
                self._qdown = quaternion_from_matrix(initial)
            elif initial.shape == (4,):
                initial /= vector_norm(initial)
                self._qdown = initial
            else:
                msg = 'initial not a quaternion or matrix'
                raise ValueError(msg)
        self._qnow = self._qpre = self._qdown

    def place(self, center: ArrayLike, radius: float) -> None:
        """Place Arcball, for example when window size changes.

        Parameters:
            center:
                Window coordinates of trackball center.
            radius:
                Radius of trackball in window coordinates.

        """
        center = numpy.asarray(center)
        self._radius = float(radius)
        self._center[0] = center[0]
        self._center[1] = center[1]

    def setaxes(self, *axes: ArrayLike) -> None:
        """Set axes to constrain rotations.

        Parameters:
            *axes:
                Direction vectors of constraint axes.
                If none are given, rotations are not constrained.

        """
        if len(axes) == 0:
            self._axes = None
        else:
            self._axes = [unit_vector(axis) for axis in axes]

    @property
    def constrain(self) -> bool:
        """Rotations are constrained to axis."""
        return self._constrain

    @constrain.setter
    def constrain(self, value: bool) -> None:
        self._constrain = bool(value)

    def down(self, point: ArrayLike) -> None:
        """Set initial cursor window coordinates and pick constrain-axis.

        Parameters:
            point:
                Window coordinates of cursor.

        """
        self._vdown = arcball_map_to_sphere(point, self._center, self._radius)
        self._qdown = self._qpre = self._qnow
        if self._constrain and self._axes is not None:
            self._axis = arcball_nearest_axis(self._vdown, self._axes)
            if self._axis is not None:
                self._vdown = arcball_constrain_to_axis(
                    self._vdown, self._axis
                )
        else:
            self._axis = None

    def drag(self, point: ArrayLike) -> None:
        """Update current cursor window coordinates.

        Parameters:
            point:
                Window coordinates of cursor.

        """
        vnow = arcball_map_to_sphere(point, self._center, self._radius)
        if self._axis is not None:
            vnow = arcball_constrain_to_axis(vnow, self._axis)
        self._qpre = self._qnow
        t = numpy.cross(self._vdown, vnow)
        if numpy.dot(t, t) < _EPS:
            self._qnow = self._qdown
        else:
            q = [numpy.dot(self._vdown, vnow), t[0], t[1], t[2]]
            self._qnow = quaternion_multiply(q, self._qdown)

    def next(self, acceleration: float = 0.0) -> None:
        """Continue rotation in direction of last drag.

        Parameters:
            acceleration:
                Fraction added to rotation of last drag.

        """
        q = quaternion_slerp(self._qpre, self._qnow, 2.0 + acceleration)
        self._qpre, self._qnow = self._qnow, q

    def matrix(self) -> NDArray[Any]:
        """Return homogeneous rotation matrix.

        Returns:
            Homogeneous rotation matrix of current orientation.

        """
        return quaternion_matrix(self._qnow)


def arcball_map_to_sphere(
    point: ArrayLike, center: ArrayLike, radius: float
) -> NDArray[Any]:
    """Return unit sphere coordinates from window coordinates.

    Parameters:
        point:
            Window coordinates of cursor.
        center:
            Window coordinates of trackball center.
        radius:
            Radius of trackball in window coordinates.

    Returns:
        Coordinates on unit sphere.

    """
    point = numpy.asarray(point)
    center = numpy.asarray(center)
    v0 = (float(point[0]) - float(center[0])) / radius
    v1 = (float(center[1]) - float(point[1])) / radius
    n = v0 * v0 + v1 * v1
    if n > 1.0:
        # position outside of sphere
        n = math.sqrt(n)
        return numpy.array([v0 / n, v1 / n, 0.0])
    return numpy.array([v0, v1, math.sqrt(1.0 - n)])


def arcball_constrain_to_axis(
    point: ArrayLike, axis: ArrayLike
) -> NDArray[Any]:
    """Return sphere point perpendicular to unit axis.

    Parameters:
        point:
            Coordinates on unit sphere.
        axis:
            Unit direction vector of constraint axis.

    Returns:
        Coordinates on unit sphere perpendicular to axis.

    """
    v = numpy.array(point, dtype=numpy.float64, copy=True)
    a = numpy.array(axis, dtype=numpy.float64, copy=True)
    v -= a * numpy.dot(a, v)  # on plane
    n = vector_norm(v)
    if n > _EPS:
        if v[2] < 0.0:
            numpy.negative(v, v)
        v /= n
        return v
    if math.hypot(a[0], a[1]) < _EPS:
        return numpy.array([1.0, 0.0, 0.0])
    return unit_vector([-a[1], a[0], 0.0])


def arcball_nearest_axis(
    point: ArrayLike, axes: Sequence[ArrayLike]
) -> ArrayLike | None:
    """Return axis whose arc is nearest to point.

    Parameters:
        point:
            Coordinates on unit sphere.
        axes:
            Unit direction vectors of constraint axes.

    Returns:
        Item of axes whose arc is nearest to point.
        None if axes is empty.

    """
    point = numpy.asarray(point, dtype=numpy.float64)
    nearest = None
    mx = -1.0
    for axis in axes:
        t = numpy.dot(arcball_constrain_to_axis(point, axis), point)
        if t > mx:
            nearest = axis
            mx = t
    return nearest


# epsilon for testing whether a number is close to zero
_EPS = numpy.finfo(float).eps * 4.0

# axis sequences for Euler angles
_NEXT_AXIS = [1, 2, 0, 1]

# map axes strings to/from tuples of inner axis, parity, repetition, frame
_AXES2TUPLE = {
    'sxyz': (0, 0, 0, 0),
    'sxyx': (0, 0, 1, 0),
    'sxzy': (0, 1, 0, 0),
    'sxzx': (0, 1, 1, 0),
    'syzx': (1, 0, 0, 0),
    'syzy': (1, 0, 1, 0),
    'syxz': (1, 1, 0, 0),
    'syxy': (1, 1, 1, 0),
    'szxy': (2, 0, 0, 0),
    'szxz': (2, 0, 1, 0),
    'szyx': (2, 1, 0, 0),
    'szyz': (2, 1, 1, 0),
    'rzyx': (0, 0, 0, 1),
    'rxyx': (0, 0, 1, 1),
    'ryzx': (0, 1, 0, 1),
    'rxzx': (0, 1, 1, 1),
    'rxzy': (1, 0, 0, 1),
    'ryzy': (1, 0, 1, 1),
    'rzxy': (1, 1, 0, 1),
    'ryxy': (1, 1, 1, 1),
    'ryxz': (2, 0, 0, 1),
    'rzxz': (2, 0, 1, 1),
    'rxyz': (2, 1, 0, 1),
    'rzyz': (2, 1, 1, 1),
}

_TUPLE2AXES = {v: k for k, v in _AXES2TUPLE.items()}


def _axes2tuple(axes: str | Sequence[int]) -> tuple[int, int, int, int]:
    """Return inner axis, parity, repetition, and frame of axes sequence.

    Parameters:
        axes:
            One of 24 axis sequences as string or encoded tuple.

    Returns:
        Inner axis, parity, repetition, and frame.

    Raises:
        ValueError: Axes is not a valid axes string or sequence.

    """
    if isinstance(axes, str):
        try:
            return _AXES2TUPLE[axes.lower()]
        except KeyError:
            msg = f'invalid axes string {axes!r}'
            raise ValueError(msg) from None
    try:
        valid = tuple(axes) in _TUPLE2AXES
    except TypeError:
        valid = False
    if not valid:
        msg = f'invalid axes sequence {axes!r}'
        raise ValueError(msg)
    firstaxis, parity, repetition, frame = axes
    return int(firstaxis), int(parity), int(repetition), int(frame)


@overload
def vector_norm(
    data: ArrayLike, axis: int | None = None, *, out: None = None
) -> float | NDArray[Any]: ...


@overload
def vector_norm(
    data: ArrayLike, axis: int | None = None, *, out: NDArray[Any]
) -> None: ...


def vector_norm(
    data: ArrayLike,
    axis: int | None = None,
    *,
    out: NDArray[Any] | None = None,
) -> float | NDArray[Any] | None:
    """Return length (Euclidean norm) of ndarray along axis.

    Parameters:
        data:
            Array of vectors.
        axis:
            Axis along which to compute norms.
            If None, compute norm of flattened array.
        out:
            Output array.
            If specified, the result is stored in out and None is returned.

    Returns:
        Norm of 1D or flattened array as float, else array of norms.
        None if out is specified.

    Examples:
        >>> vector_norm([3, 4])
        5.0

        Return lengths of vectors along axis, here rows:

        >>> v = numpy.array([[3, 4, 0], [0, 0, 12]])
        >>> vector_norm(v, axis=1)
        array([ 5., 12.])
        >>> out = numpy.empty(2)
        >>> vector_norm(v, axis=1, out=out)
        >>> out
        array([ 5., 12.])

        Without axis, return the norm of the flattened array:

        >>> vector_norm(v)
        13.0

    """
    data = numpy.array(data, dtype=numpy.float64, copy=True)
    if out is None:
        if data.ndim == 1:
            return math.sqrt(numpy.dot(data, data))
        data *= data
        if axis is None:
            return math.sqrt(numpy.sum(data))
        out = numpy.atleast_1d(numpy.sum(data, axis=axis))
        numpy.sqrt(out, out=out)
        return out
    data *= data
    numpy.sum(data, axis=axis, out=out)
    numpy.sqrt(out, out=out)
    return None


@overload
def unit_vector(
    data: ArrayLike, axis: int | None = None, *, out: None = None
) -> NDArray[Any]: ...


@overload
def unit_vector(
    data: ArrayLike, axis: int | None = None, *, out: NDArray[Any]
) -> None: ...


def unit_vector(
    data: ArrayLike,
    axis: int | None = None,
    *,
    out: NDArray[Any] | None = None,
) -> NDArray[Any] | None:
    """Return ndarray normalized by length (Euclidean norm) along axis.

    Parameters:
        data:
            Array of vectors.
        axis:
            Axis along which to normalize.
            If None, normalize flattened array.
        out:
            Output array.
            If specified, the result is stored in out and None is returned.

    Returns:
        Normalized array. None if out is specified.

    Raises:
        ValueError:
            Vector has zero length.

    Examples:
        >>> unit_vector([3, 4])
        array([0.6, 0.8])

        Normalize vectors along axis, here rows:

        >>> v = [[3, 4, 0], [0, 0, 2]]
        >>> unit_vector(v, axis=1)
        array([[0.6, 0.8, 0. ],
               [0. , 0. , 1. ]])
        >>> out = numpy.empty((2, 3))
        >>> unit_vector(v, axis=1, out=out)
        >>> out
        array([[0.6, 0.8, 0. ],
               [0. , 0. , 1. ]])

        Zero-length vectors cannot be normalized:

        >>> unit_vector([0, 0, 0])
        Traceback (most recent call last):
         ...
        ValueError: zero-length vector cannot be normalized

    """
    if out is None:
        data = numpy.array(data, dtype=numpy.float64, copy=True)
        if data.ndim == 1:
            if data.size == 0:
                return data
            norm = math.sqrt(numpy.dot(data, data))
            if norm < _EPS:
                msg = 'zero-length vector cannot be normalized'
                raise ValueError(msg)
            data /= norm
            return data
    else:
        if out is not data:
            out[:] = numpy.asarray(data)
        data = out
    length = numpy.atleast_1d(numpy.sum(data * data, axis))
    numpy.sqrt(length, length)
    if data.size > 0 and numpy.any(length < _EPS):
        msg = 'zero-length vector cannot be normalized'
        raise ValueError(msg)
    if axis is not None:
        length = numpy.expand_dims(length, axis)
    data /= length
    if out is None:
        return data
    return None


def random_vector(size: int | tuple[int, ...]) -> NDArray[Any]:
    """Return array of random doubles in the half-open interval [0.0, 1.0).

    Parameters:
        size:
            Shape of returned array.

    Returns:
        Array of uniformly distributed random numbers.

    Examples:
        >>> v = random_vector(3)
        >>> v.shape, bool(numpy.all((v >= 0.0) & (v < 1.0)))
        ((3,), True)

    """
    return RNG.random(size)


def vector_product(
    v0: ArrayLike, v1: ArrayLike, axis: int = 0
) -> NDArray[Any]:
    """Return vector perpendicular to vectors.

    Parameters:
        v0, v1:
            Arrays of 3D vectors.
        axis:
            Axis along which vectors are defined.

    Returns:
        Cross product of v0 and v1.

    Examples:
        >>> vector_product([1, 0, 0], [0, 1, 0])
        array([0, 0, 1])

        Arrays of vectors are given as columns by default:

        >>> vector_product([[1, 0], [0, 1], [0, 0]], [[0, 0], [1, 0], [0, 1]])
        array([[0, 1],
               [0, 0],
               [1, 0]])

        Use axis=1 for vectors given as rows:

        >>> vector_product(
        ...     [[1, 0, 0], [0, 1, 0]], [[0, 1, 0], [0, 0, 1]], axis=1
        ... )
        array([[0, 0, 1],
               [1, 0, 0]])

    """
    return numpy.cross(numpy.asarray(v0), numpy.asarray(v1), axis=axis)


def angle_between_vectors(
    v0: ArrayLike, v1: ArrayLike, axis: int = 0, *, directed: bool = True
) -> NDArray[Any]:
    """Return angle between vectors.

    Parameters:
        v0, v1:
            Arrays of vectors.
        axis:
            Axis along which vectors are defined.
        directed:
            Vectors are directed.
            If False, vectors are interpreted as undirected axes and the
            maximum angle is pi/2.

    Returns:
        Angles in radians.

    Examples:
        >>> math.degrees(angle_between_vectors([1, 0, 0], [0, 1, 0]))
        90.0
        >>> math.degrees(angle_between_vectors([1, 0, 0], [-1, 0, 0]))
        180.0
        >>> math.degrees(
        ...     angle_between_vectors([1, 0, 0], [-1, 0, 0], directed=False)
        ... )
        0.0

        Arrays of vectors are given as columns by default:

        >>> v0 = [[1, 1], [0, 1], [0, 0]]
        >>> v1 = [[0, 1], [1, 0], [0, 0]]
        >>> numpy.degrees(angle_between_vectors(v0, v1)).round(4)
        array([90., 45.])

    """
    v0 = numpy.asarray(v0, dtype=numpy.float64)
    v1 = numpy.asarray(v1, dtype=numpy.float64)
    dot = numpy.sum(v0 * v1, axis=axis)
    dot /= vector_norm(v0, axis=axis) * vector_norm(v1, axis=axis)
    dot = numpy.clip(dot, -1.0, 1.0)
    return numpy.arccos(dot if directed else numpy.fabs(dot))


def inverse_matrix(matrix: ArrayLike) -> NDArray[Any]:
    """Return inverse of square transformation matrix.

    Parameters:
        matrix:
            Square transformation matrix.

    Returns:
        Inverse matrix.

    Examples:
        >>> M = translation_matrix([1, 2, 3])
        >>> inverse_matrix(M) @ [1, 2, 3, 1]
        array([0., 0., 0., 1.])
        >>> numpy.allclose(inverse_matrix(M), translation_matrix([-1, -2, -3]))
        True

    """
    return numpy.linalg.inv(numpy.asarray(matrix))


def concatenate_matrices(*matrices: ArrayLike) -> NDArray[Any]:
    """Return concatenation of series of transformation matrices.

    Parameters:
        *matrices:
            Homogeneous transformation matrices.

    Returns:
        Product of matrices. Identity matrix if no matrices are given.

    Examples:
        The matrices are multiplied left to right, such that the rightmost
        matrix is applied first. Order matters:

        >>> T = translation_matrix([1, 0, 0])
        >>> S = scale_matrix(2)
        >>> concatenate_matrices(T, S) @ [1, 0, 0, 1]
        array([3., 0., 0., 1.])
        >>> concatenate_matrices(S, T) @ [1, 0, 0, 1]
        array([4., 0., 0., 1.])

    """
    M = numpy.identity(4)
    for i in matrices:
        M = numpy.dot(M, i)
    return M


def is_same_transform(matrix0: ArrayLike, matrix1: ArrayLike) -> bool:
    """Return True if two matrices perform same transformation.

    Parameters:
        matrix0, matrix1:
            Homogeneous transformation matrices.

    Returns:
        Matrices are equal up to scalar factor.

    Examples:
        Homogeneous matrices that differ by a scalar factor perform the same
        transformation:

        >>> M = rotation_matrix(0.5, [0, 0, 1])
        >>> is_same_transform(M, M * 2)
        True
        >>> is_same_transform(M, rotation_matrix(0.5, [0, 1, 0]))
        False

    """
    matrix0 = numpy.array(matrix0, dtype=numpy.float64, copy=True)
    matrix0 /= matrix0[3, 3]
    matrix1 = numpy.array(matrix1, dtype=numpy.float64, copy=True)
    matrix1 /= matrix1[3, 3]
    return bool(numpy.allclose(matrix0, matrix1))


def is_same_quaternion(q0: ArrayLike, q1: ArrayLike) -> bool:
    """Return True if two quaternions are equal or opposite.

    Parameters:
        q0, q1:
            Quaternions as [w, x, y, z].

    Returns:
        Quaternions are equal or opposite.

    Examples:
        Quaternions q and -q represent the same rotation:

        >>> q = quaternion_about_axis(0.5, [0, 0, 1])
        >>> is_same_quaternion(q, -q)
        True

    """
    q0 = numpy.array(q0)
    q1 = numpy.array(q1)
    return bool(numpy.allclose(q0, q1) or numpy.allclose(q0, -q1))


def _import_module(
    name: str,
    package: str | None = None,
    *,
    warn: bool = True,
    postfix: str = '_py',
    ignore: str = '_',
) -> bool:
    """Try import all public attributes from module into global namespace.

    Existing attributes with name clashes are renamed with postfix.
    Attributes starting with underscore are ignored by default.

    Parameters:
        name:
            Name of module to import.
        package:
            Package for relative import of module.
        warn:
            Warn on import failure or missing Python implementation.
        postfix:
            Suffix appended to names of replaced attributes.
        ignore:
            Prefix of attribute names to skip.

    Returns:
        Module was imported.

    """
    import warnings
    from importlib import import_module

    global __all__  # noqa: PLW0603

    try:
        if not package:
            module = import_module(name)
        else:
            module = import_module('.' + name, package=package)
    except ImportError as exc:
        if warn:
            warnings.warn(str(exc), stacklevel=2)
    else:
        for attr in dir(module):
            if ignore and attr.startswith(ignore):
                continue
            if postfix:
                if attr in globals():
                    globals()[attr + postfix] = globals()[attr]
                    __all__ += [attr + postfix]
                elif warn:
                    warnings.warn(
                        'no Python implementation of ' + attr, stacklevel=2
                    )
            globals()[attr] = getattr(module, attr)
        return True
    return False


if os.environ.get('TRANSFORMATIONS_NO_C_EXTENSION') != '1':
    _import_module('_transformations', __package__)
