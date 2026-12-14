"""
Geometric domain wall measurements and periodic topology.

Author: Amir Isaac Theodile
"""

import numpy as np

from scipy.ndimage import label
from skimage.measure import find_contours


def lattice_wall_length(phi, dx, periodic=True):
    """Estimate wall length using lattice sign crossings."""

    mask = np.asarray(phi) >= 0

    if periodic:

        horizontal = np.count_nonzero(
            mask != np.roll(mask, 1, axis=1)
        )

        vertical = np.count_nonzero(
            mask != np.roll(mask, 1, axis=0)
        )

    else:

        horizontal = np.count_nonzero(
            mask[:, 1:] != mask[:, :-1]
        )

        vertical = np.count_nonzero(
            mask[1:, :] != mask[:-1, :]
        )

    return dx*(horizontal+vertical)


def geometric_contours(phi, dx, periodic=True):
    """Extract piecewise-linear zero-level contours."""

    phi = np.asarray(phi, dtype=float)

    if periodic:

        phi = np.pad(
            phi,
            ((0, 1), (0, 1)),
            mode="wrap"
        )

    contours = find_contours(
        phi,
        level=0.0,
        fully_connected="high"
    )

    return [
        contour*dx
        for contour in contours
    ]


def geometric_wall_length(phi, dx, periodic=True):
    """Measure Euclidean length of zero-level contours."""

    contours = geometric_contours(
        phi, dx, periodic
    )

    return sum(
        np.linalg.norm(
            np.diff(contour, axis=0),
            axis=1
        ).sum()
        for contour in contours
    )


def geometric_wall_density(phi, dx):
    """Wall length divided by comoving lattice area."""

    phi = np.asarray(phi)

    return geometric_wall_length(
        phi, dx
    )/(phi.size*dx**2)


def periodic_components(mask):
    """
    Connected components on a periodic square lattice.

    Uses eight-neighbor connectivity, corresponding
    to occupied closed square cells.
    """

    mask = np.asarray(mask, dtype=bool)

    ny, nx = mask.shape

    labels, count = label(
        mask,
        structure=np.ones((3, 3), dtype=int)
    )

    parent = np.arange(count+1)


    def root(x):

        while parent[x] != x:

            parent[x] = parent[parent[x]]

            x = parent[x]

        return x


    def union(a, b):

        if a != 0 and b != 0:

            ra = root(a)
            rb = root(b)

            if ra != rb:
                parent[rb] = ra


    # Periodic top-bottom boundary

    for j in range(nx):

        for offset in (-1, 0, 1):

            union(
                labels[0, j],
                labels[-1, (j+offset) % nx]
            )

    # Periodic left-right boundary

    for i in range(ny):

        for offset in (-1, 0, 1):

            union(
                labels[i, 0],
                labels[(i+offset) % ny, -1]
            )

    merged = labels.copy()

    for index in range(1, count+1):

        merged[labels == index] = root(index)

    occupied = merged[merged > 0]

    _, areas = np.unique(
        occupied,
        return_counts=True
    )

    return len(areas), areas


def periodic_euler_characteristic(mask):
    """Euler characteristic of a periodic cubical complex."""

    mask = np.asarray(mask, dtype=bool)

    faces = np.count_nonzero(mask)

    horizontal_edges = np.count_nonzero(
        mask | np.roll(mask, 1, axis=0)
    )

    vertical_edges = np.count_nonzero(
        mask | np.roll(mask, 1, axis=1)
    )

    vertices = np.count_nonzero(

        mask

        | np.roll(mask, 1, axis=0)

        | np.roll(mask, 1, axis=1)

        | np.roll(
            np.roll(mask, 1, axis=0),
            1,
            axis=1
        )
    )

    return int(
        vertices
        - horizontal_edges
        - vertical_edges
        + faces
    )


def periodic_betti_numbers(mask):
    """Compute Betti numbers of a periodic cubical complex."""

    mask = np.asarray(mask, dtype=bool)

    beta0, _ = periodic_components(mask)

    beta2 = int(mask.all())

    chi = periodic_euler_characteristic(mask)

    beta1 = beta0+beta2-chi

    return int(beta0), int(beta1), int(beta2)


def domain_areas(mask, dx):
    """Areas of connected periodic domains."""

    _, counts = periodic_components(mask)

    return counts.astype(float)*dx**2


def characteristic_domain_length(mask, dx):
    """Area-weighted characteristic domain length."""

    areas = domain_areas(mask, dx)

    if areas.size == 0:
        return np.nan

    return np.sqrt(
        np.sum(areas**2)/np.sum(areas)
    )