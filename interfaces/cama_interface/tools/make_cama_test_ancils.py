#!/usr/bin/env python3
"""
Create TEST ancillaries for running CaMa-Flood in the LFRic coupled model, for
when the CaMa-Flood map (which needs registration) and weights from the
remapping suite are not available. Do not use them for science.

Sub-commands:

map
    Make a global 15 minute CaMa-Flood map from the JULES TRIP river routing
    ancillary (qrparm.rivseq.nc), so that the river mouths are those of the
    JULES river model and match the NEMO river numbers. Every 1 degree TRIP
    cell is 4x4 map pixels. The pixels flow to the middle pixel of their TRIP
    cell, and the middle pixels follow the TRIP directions along a path of
    pixels (a spoke) out of the cell and into the next one. River width, depth,
    slope and the floodplain profile are made up from the area drained and the
    elevation, with relations fitted to the Mekong sample map of CaMa-Flood, and
    the Manning coefficient is constant.

weights
    Make the OASIS weights from the LFRic mesh to the map grid
    (rmp_lfricT_to_camaT_conservative1st_dstarea_nomask.nc). The LFRic mesh
    cells are taken from an existing weights file of the coupled model, such
    as rmp_lfricT_to_rivT_conservative1st_dstarea_nomask.nc. They are
    approximate, first order, destination area normalised conservative weights:
    each LFRic cell is sampled on a fine grid of points, and the area is
    shared between the map pixels the points fall in. ESMF, which makes the
    weights of the coupled model, is not needed. The rows of the map grid run
    from north to south and the index of a pixel is x + (y - 1) * nx.

check-weights
    Compare two weights files of the same grids (for example these and ESMF
    ones) and report the difference.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

EARTH_RADIUS = 6371229.0
# TRIP direction codes 1 to 8 are N, NE, E, SE, S, SW, W, NW (as steps of the
# row, which runs north to south, and of the column); 9 is a river mouth and
# 10 an inland basin
TRIP_STEPS = {
    1: (-1, 0), 2: (-1, 1), 3: (0, 1), 4: (1, 1),
    5: (1, 0), 6: (1, -1), 7: (0, -1), 8: (-1, -1),
}
TRIP_MOUTH = 9
TRIP_INLAND = 10
CAMA_MOUTH = -9
CAMA_INLAND = -10
MISSING = -9999
BLOCK = 4  # map pixels per TRIP cell, in each direction
NUM_FLOODPLAIN_LAYERS = 10

# Floodplain profile (height of each of the 10 layers above the river bank, m) by
# the elevation of the pixel. These are the medians of the Mekong sample map of
# CaMa-Flood in elevation bands, given for the typical elevation of each band.
FLOODPLAIN_ELEVATION = np.array([15.0, 100.0, 330.0, 900.0, 2500.0])
FLOODPLAIN_HEIGHT = np.array([
    [7.7, 13.8, 20.3, 28.5, 37.5, 49.0, 66.0, 92.2, 142.2, 589.6],
    [22.6, 41.4, 64.7, 92.2, 123.5, 167.4, 224.8, 299.6, 416.2, 944.0],
    [118.6, 199.0, 262.7, 329.2, 391.8, 459.7, 538.0, 631.7, 766.6, 1342.6],
    [206.2, 326.5, 417.3, 503.9, 578.3, 661.2, 746.5, 861.6, 998.1, 1599.2],
    [202.5, 335.5, 424.2, 507.9, 593.1, 681.3, 764.6, 860.3, 980.4, 1469.4],
])


def floodplain_profile(elevation):
    """The heights of the floodplain layers at each pixel from its elevation:
    a list of arrays, one for each layer, that increase with the layer."""
    log_elevation = np.log10(np.maximum(elevation, 1.0))
    nodes = np.log10(FLOODPLAIN_ELEVATION)
    return [
        np.interp(log_elevation, nodes, FLOODPLAIN_HEIGHT[:, layer])
        for layer in range(NUM_FLOODPLAIN_LAYERS)
    ]


# ---------------------------------------------------------------------------
# map
# ---------------------------------------------------------------------------
def read_trip_directions(path):
    """TRIP directions as (lat, lon) from the north, with longitudes
    -180 to 180, and 0 for ocean."""
    from netCDF4 import Dataset  # pylint: disable=import-outside-toplevel

    with Dataset(path) as nc:
        direction = np.ma.filled(nc["river_routing_direction"][:], 0)
        lon = np.asarray(nc["longitude"][:], dtype=float)
        lat = np.asarray(nc["latitude"][:], dtype=float)
    direction = np.rint(direction).astype(int)
    direction[direction < 0] = 0
    if lat[0] < lat[-1]:
        direction = direction[::-1]
    # Roll so the first column is the one west of -180 degrees
    first = int(np.argmin(np.abs(((lon + 180.0) % 360.0) - 0.5)))
    return np.roll(direction, -first, axis=1)


# Pixels (row, column in the 4x4 block of a TRIP cell) from the middle pixel
# (2, 2) to the edge of the block, for the flow in each direction. The spokes
# do not share pixels, and the end of the spoke towards a neighbour is next to
# the end of the spoke of that neighbour towards this cell, so a river leaves a
# cell along one spoke and enters the next along its opposite one.
SPOKES = {
    1: [(1, 2), (0, 2)], 2: [(1, 3), (0, 3)], 3: [(2, 3)], 4: [(3, 3)],
    5: [(3, 2)], 6: [(3, 1), (3, 0)], 7: [(2, 1), (2, 0)], 8: [(1, 1), (0, 0)],
}
OPPOSITE = {1: 5, 2: 6, 3: 7, 4: 8, 5: 1, 6: 2, 7: 3, 8: 4}
MIDDLE = (2, 2)


def build_network(direction):
    """The pixel the flow goes to, as 1-based (x, y) of the map or a code for
    a mouth, for the pixels of the map (rows from the north)."""
    ny1, nx1 = direction.shape
    ny, nx = ny1 * BLOCK, nx1 * BLOCK
    land = np.kron(direction > 0, np.ones((BLOCK, BLOCK), dtype=bool))
    rows, cols = np.mgrid[0:ny, 0:nx]

    # Pixels flow to the middle pixel of their TRIP cell
    centre_row = (rows // BLOCK) * BLOCK + MIDDLE[0]
    centre_col = (cols // BLOCK) * BLOCK + MIDDLE[1]
    next_x = np.where(land, cols + np.sign(centre_col - cols) + 1, MISSING)
    next_y = np.where(land, rows + np.sign(centre_row - rows) + 1, MISSING)

    def flow(row, col, to_row, to_col):
        next_x[row, col % nx] = to_col % nx + 1
        next_y[row, col % nx] = to_row + 1

    cell_rows, cell_cols = np.nonzero(direction > 0)
    for code in range(1, TRIP_INLAND + 1):
        selected = direction[cell_rows, cell_cols] == code
        row0 = cell_rows[selected] * BLOCK
        col0 = cell_cols[selected] * BLOCK
        mid_row, mid_col = row0 + MIDDLE[0], col0 + MIDDLE[1]
        if code not in TRIP_STEPS:
            mouth = CAMA_MOUTH if code == TRIP_MOUTH else CAMA_INLAND
            next_x[mid_row, mid_col] = mouth
            next_y[mid_row, mid_col] = mouth
            continue

        # Out along the spoke of the cell, and then into the next cell
        step_row, step_col = TRIP_STEPS[code]
        chain = [(mid_row, mid_col)] + [
            (row0 + dr, col0 + dc) for dr, dc in SPOKES[code]
        ]
        for here, there in zip(chain[:-1], chain[1:]):
            flow(here[0], here[1], there[0], there[1])
        flow(chain[-1][0], chain[-1][1], chain[-1][0] + step_row, chain[-1][1] + step_col)

        # In along the opposite spoke of the next cell to its middle pixel
        row0_next = row0 + step_row * BLOCK
        col0_next = col0 + step_col * BLOCK
        spoke = SPOKES[OPPOSITE[code]]
        chain = [(row0_next + dr, col0_next + dc) for dr, dc in spoke][::-1]
        chain.append((row0_next + MIDDLE[0], col0_next + MIDDLE[1]))
        for here, there in zip(chain[:-1], chain[1:]):
            flow(here[0], here[1], there[0], there[1])
    return next_x.astype(np.int32), next_y.astype(np.int32)


def flow_levels(next_x, next_y):
    """Number of pixels to the mouth of every pixel (-1 for ocean), and the
    flat index of the pixel flowed to (-1 for none)."""
    ny, nx = next_x.shape
    land = (next_x != MISSING).ravel()
    downstream = np.where(next_x > 0, (next_y - 1) * nx + (next_x - 1), -1).ravel()
    downstream[~land] = -1
    level = np.full(ny * nx, -1, dtype=np.int64)
    level[land & (downstream < 0)] = 0
    todo = np.nonzero(land & (level < 0))[0]
    while todo.size:
        down_level = level[downstream[todo]]
        done = down_level >= 0
        if not done.any():
            raise ValueError(f"{todo.size} pixels do not reach a river mouth")
        level[todo[done]] = down_level[done] + 1
        todo = todo[~done]
    return level.reshape(ny, nx), downstream.reshape(ny, nx)


def map_command(args):
    """Write the CaMa-Flood map."""
    direction = read_trip_directions(args.trip_file)
    next_x, next_y = build_network(direction)
    ny, nx = next_x.shape
    land = next_x != MISSING
    level, downstream = flow_levels(next_x, next_y)

    dlon = 360.0 / nx
    dlat = 180.0 / ny
    lat_n = np.radians(90.0 - np.arange(ny) * dlat)
    lat_s = np.radians(90.0 - (np.arange(ny) + 1) * dlat)
    lat_c = (lat_n + lat_s) / 2
    lon_c = np.radians(-180.0 + (np.arange(nx) + 0.5) * dlon)
    area = np.broadcast_to(
        (EARTH_RADIUS**2 * np.radians(dlon) * (np.sin(lat_n) - np.sin(lat_s)))[:, None],
        (ny, nx),
    )

    # Distance to the pixel flowed to, and for mouths the size of the pixel
    rows = np.arange(ny * nx) // nx
    cols = np.arange(ny * nx) % nx
    down = downstream.ravel()
    has_down = down >= 0
    dist = np.sqrt(area.ravel())
    d_rows, d_cols = down[has_down] // nx, down[has_down] % nx
    lat1, lat2 = lat_c[rows[has_down]], lat_c[d_rows]
    dlam = lon_c[d_cols] - lon_c[cols[has_down]]
    hav = np.sin((lat2 - lat1) / 2) ** 2 + np.cos(lat1) * np.cos(lat2) * np.sin(dlam / 2) ** 2
    dist[has_down] = 2 * EARTH_RADIUS * np.arcsin(np.sqrt(hav))
    dist = dist.reshape(ny, nx)

    # Area drained: add the pixels from the headwaters down
    upa = np.where(land, area, 0.0).ravel().copy()
    order = np.argsort(-level.ravel(), kind="stable")
    for start, stop in _level_runs(level.ravel()[order]):
        idx = order[start:stop]
        idx = idx[has_down[idx]]
        np.add.at(upa, down[idx], upa[idx])
    upa = upa.reshape(ny, nx)
    upa_km2 = np.maximum(upa / 1.0e6, 1.0)

    # River width, depth and slope from the area drained. The relations are fitted
    # to the Mekong sample map of CaMa-Flood (width = 0.415 area^0.50, at least 5 m;
    # depth = 0.084 area^0.31, at least 1 m; slope = 0.0077 area^-0.26), with area in km2
    width = np.maximum(0.415 * upa_km2**0.498, 5.0)
    depth = np.clip(0.0836 * upa_km2**0.313, 1.0, 60.0)
    slope = np.clip(0.00772 * upa_km2**-0.263, 1.0e-5, 1.0e-2)

    # Elevation of the river bank: up from the mouth by the slope
    elevation = np.where(next_x < 0, 1.0, 0.0).ravel()
    step = (slope * dist).ravel()
    by_level = np.argsort(level.ravel(), kind="stable")
    for start, stop in _level_runs(level.ravel()[by_level]):
        idx = by_level[start:stop]
        idx = idx[has_down[idx]]
        elevation[idx] = elevation[down[idx]] + step[idx]
    elevation = elevation.reshape(ny, nx)

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    def write(name, values, dtype="<f4"):
        np.where(land, values, MISSING).astype(dtype).tofile(out / name)

    np.concatenate([next_x.ravel(), next_y.ravel()]).astype("<i4").tofile(out / "nextxy.bin")
    write("ctmare.bin", area)
    write("elevtn.bin", elevation)
    write("nxtdst.bin", dist)
    write("rivlen.bin", dist)
    write("rivwth_gwdlr.bin", width)
    write("rivhgt.bin", depth)
    write("rivman.bin", np.full((ny, nx), 0.03))
    profile = floodplain_profile(elevation)
    np.concatenate([np.where(land, layer, MISSING).ravel() for layer in profile]).astype(
        "<f4").tofile(out / "fldhgt.bin")
    # No bifurcation channels. CaMa-Flood fails to write its restart for an empty
    # list, so there is one channel between two pixels whose width is zero
    # at every level, which makes it inactive.
    pair_rows, pair_cols = np.nonzero(land[:, :-1] & land[:, 1:])
    row, col = pair_rows[0], pair_cols[0]
    widths = " ".join(["0.0"] * NUM_FLOODPLAIN_LAYERS)
    (out / "bifprm.txt").write_text(
        f"1 {NUM_FLOODPLAIN_LAYERS}\n"
        f"{col + 1} {row + 1} {col + 2} {row + 1} {dist[row, col]:.1f} "
        f"{elevation[row, col]:.2f} 1.0 {widths}\n"
    )
    mouths = int((next_x == CAMA_MOUTH).sum())
    print(f"{int(land.sum())} land pixels, {mouths} river mouths to the ocean, "
          f"{int((next_x == CAMA_INLAND).sum())} inland basins, "
          f"{int(level.max())} pixels in the longest river")
    print(f"Written to {out}")


def _level_runs(sorted_levels):
    """Start and stop of each run of equal values of a sorted array, skipping
    ocean (negative levels)."""
    change = np.nonzero(np.diff(sorted_levels))[0] + 1
    starts = np.concatenate([[0], change])
    stops = np.concatenate([change, [sorted_levels.size]])
    return [(a, b) for a, b in zip(starts, stops) if sorted_levels[a] >= 0]


# ---------------------------------------------------------------------------
# weights
# ---------------------------------------------------------------------------
def read_source_grid(path):
    """The LFRic cells from a weights file of the coupled model."""
    from netCDF4 import Dataset  # pylint: disable=import-outside-toplevel

    with Dataset(path) as nc:
        grid = {
            name: np.asarray(nc[f"src_grid_{name}"][:])
            for name in ("center_lat", "center_lon", "corner_lat", "corner_lon", "area")
        }
        grid["dims"] = np.asarray(nc["src_grid_dims"][:])
    return grid


def sample_weights(grid, nx, ny, west, east, north, south, samples):
    """Overlap of every source cell with the destination pixels: (src, dst,
    area) with area in steradians."""
    dlon = (east - west) / nx
    dlat = (north - south) / ny
    n_src = grid["area"].size
    corners = np.stack(
        [
            np.cos(np.radians(grid["corner_lat"])) * np.cos(np.radians(grid["corner_lon"])),
            np.cos(np.radians(grid["corner_lat"])) * np.sin(np.radians(grid["corner_lon"])),
            np.sin(np.radians(grid["corner_lat"])),
        ],
        axis=-1,
    )  # (n_src, 4, 3), counter-clockwise
    frac = (np.arange(samples) + 0.5) / samples
    u, v = np.meshgrid(frac, frac, indexing="ij")
    u, v = u.ravel()[None, :, None], v.ravel()[None, :, None]

    src_all, dst_all, area_all = [], [], []
    chunk = 512
    for start in range(0, n_src, chunk):
        c = corners[start:start + chunk][:, None, :, :]  # (n, 1, 4, 3)
        c0, c1, c2, c3 = c[:, :, 0], c[:, :, 1], c[:, :, 2], c[:, :, 3]
        point = (1 - u) * (1 - v) * c0 + u * (1 - v) * c1 + u * v * c2 + (1 - u) * v * c3
        d_u = (1 - v) * (c1 - c0) + v * (c2 - c3)
        d_v = (1 - u) * (c3 - c0) + u * (c2 - c1)
        norm = np.linalg.norm(point, axis=-1)
        # Area on the unit sphere that each sample stands for
        density = np.abs(np.einsum("nsk,nsk->ns", point, np.cross(d_u, d_v))) / norm**3
        density /= density.sum(axis=1, keepdims=True)
        weight = density * grid["area"][start:start + chunk, None]
        point /= norm[..., None]
        lat = np.degrees(np.arcsin(np.clip(point[..., 2], -1, 1)))
        lon = np.degrees(np.arctan2(point[..., 1], point[..., 0]))
        i = np.floor((lon - west) / dlon).astype(np.int64) % nx
        j = np.clip(np.floor((north - lat) / dlat).astype(np.int64), 0, ny - 1)
        key = (np.arange(start, start + point.shape[0])[:, None] * (nx * ny) + j * nx + i).ravel()
        unique, inverse = np.unique(key, return_inverse=True)
        area = np.bincount(inverse, weights=weight.ravel())
        src_all.append(unique // (nx * ny))
        dst_all.append(unique % (nx * ny))
        area_all.append(area)
    return np.concatenate(src_all), np.concatenate(dst_all), np.concatenate(area_all)


def weights_command(args):
    """Write the weights file."""
    from netCDF4 import Dataset  # pylint: disable=import-outside-toplevel

    grid = read_source_grid(args.source_weights_file)
    nx, ny = args.nx, args.ny
    src, dst, overlap = sample_weights(
        grid, nx, ny, args.west, args.east, args.north, args.south, args.samples
    )
    # A pixel that no sample falls in (such as one next to the poles, which is
    # smaller than the spacing of the samples) takes the LFRic cell at its centre
    total = np.bincount(dst, weights=overlap, minlength=nx * ny)
    missed = np.nonzero(total <= 0)[0]
    if missed.size:
        dlon_deg = (args.east - args.west) / nx
        dlat_deg = (args.north - args.south) / ny
        lat = np.radians(args.north - (missed // nx + 0.5) * dlat_deg)
        lon = np.radians(args.west + (missed % nx + 0.5) * dlon_deg)
        centre = np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], axis=-1)
        c_lat, c_lon = np.radians(grid["center_lat"]), np.radians(grid["center_lon"])
        cells = np.stack([np.cos(c_lat) * np.cos(c_lon), np.cos(c_lat) * np.sin(c_lon), np.sin(c_lat)], axis=-1)
        nearest = np.concatenate([
            np.argmax(centre[k:k + 512] @ cells.T, axis=1) for k in range(0, missed.size, 512)
        ])
        src = np.concatenate([src, nearest])
        dst = np.concatenate([dst, missed])
        overlap = np.concatenate([overlap, np.ones(missed.size)])
        print(f"{missed.size} map pixels without a sample take the nearest LFRic cell")
    # Normalise by the area of the destination pixel that is covered
    total = np.bincount(dst, weights=overlap, minlength=nx * ny)
    weights = overlap / total[dst]

    dlon = (args.east - args.west) / nx
    dlat = (args.north - args.south) / ny
    lat_n = args.north - np.arange(ny) * dlat
    lat_s = lat_n - dlat
    lat_c = np.repeat((lat_n + lat_s) / 2, nx)
    lon_c = np.tile(args.west + (np.arange(nx) + 0.5) * dlon, ny)
    dst_area = np.repeat(
        np.radians(dlon) * (np.sin(np.radians(lat_n)) - np.sin(np.radians(lat_s))), nx
    )
    corner_lon = np.stack(
        [lon_c - dlon / 2, lon_c + dlon / 2, lon_c + dlon / 2, lon_c - dlon / 2], axis=-1)
    corner_lat = np.stack(
        [np.repeat(lat_s, nx)] * 2 + [np.repeat(lat_n, nx)] * 2, axis=-1)

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    n_src = grid["area"].size
    with Dataset(args.output, "w", format="NETCDF3_64BIT_OFFSET") as nc:
        for name, size in (
            ("src_grid_size", n_src), ("dst_grid_size", nx * ny),
            ("src_grid_corners", 4), ("dst_grid_corners", 4),
            ("src_grid_rank", 2), ("dst_grid_rank", 2),
            ("num_links", weights.size), ("num_wgts", 1),
        ):
            nc.createDimension(name, size)

        def put(name, kind, dims, values, units=None):
            var = nc.createVariable(name, kind, dims)
            if units:
                var.units = units
            var[:] = values

        put("src_grid_dims", "i4", ("src_grid_rank",), grid["dims"])
        put("dst_grid_dims", "i4", ("dst_grid_rank",), [nx, ny])
        put("src_grid_center_lat", "f8", ("src_grid_size",), grid["center_lat"], "degrees")
        put("dst_grid_center_lat", "f8", ("dst_grid_size",), lat_c, "degrees")
        put("src_grid_center_lon", "f8", ("src_grid_size",), grid["center_lon"], "degrees")
        put("dst_grid_center_lon", "f8", ("dst_grid_size",), lon_c, "degrees")
        put("src_grid_corner_lat", "f8", ("src_grid_size", "src_grid_corners"),
            grid["corner_lat"], "degrees")
        put("src_grid_corner_lon", "f8", ("src_grid_size", "src_grid_corners"),
            grid["corner_lon"], "degrees")
        put("dst_grid_corner_lat", "f8", ("dst_grid_size", "dst_grid_corners"),
            corner_lat, "degrees")
        put("dst_grid_corner_lon", "f8", ("dst_grid_size", "dst_grid_corners"),
            corner_lon, "degrees")
        put("src_grid_imask", "i4", ("src_grid_size",), np.ones(n_src, dtype=int), "unitless")
        put("dst_grid_imask", "i4", ("dst_grid_size",), np.ones(nx * ny, dtype=int), "unitless")
        put("src_grid_area", "f8", ("src_grid_size",), grid["area"], "square radians")
        put("dst_grid_area", "f8", ("dst_grid_size",), dst_area, "square radians")
        put("src_grid_frac", "f8", ("src_grid_size",), np.ones(n_src), "unitless")
        put("dst_grid_frac", "f8", ("dst_grid_size",), np.ones(nx * ny), "unitless")
        put("src_address", "i4", ("num_links",), src + 1)
        put("dst_address", "i4", ("num_links",), dst + 1)
        put("remap_matrix", "f8", ("num_links", "num_wgts"), weights[:, None])
        nc.title = "Approximate conservative weights, made by make_cama_test_ancils.py"
        nc.description = "weights lfricT -> camaT (test data, not ESMF)"
    print(f"{weights.size} links for {n_src} source cells and {nx * ny} map pixels")
    print(f"Written to {args.output}")


def read_links(path):
    """Links of a weights file as a dictionary (src, dst) -> weight."""
    from netCDF4 import Dataset  # pylint: disable=import-outside-toplevel

    with Dataset(path) as nc:
        src = np.asarray(nc["src_address"][:], dtype=np.int64)
        dst = np.asarray(nc["dst_address"][:], dtype=np.int64)
        wgt = np.asarray(nc["remap_matrix"][:])[:, 0]
        size = int(nc.dimensions["dst_grid_size"].size)
        src_size = int(nc.dimensions["src_grid_size"].size)
    return src, dst, wgt, size, src_size


def check_command(args):
    """Compare two weights files."""
    s1, d1, w1, size, src_size = read_links(args.weights)
    s2, d2, w2, size2, _ = read_links(args.reference)
    if size != size2:
        raise ValueError("The files have different destination grids")
    key1, key2 = s1 * size + d1, s2 * size + d2
    union = np.union1d(key1, key2)
    a = np.zeros(union.size)
    b = np.zeros(union.size)
    a[np.searchsorted(union, key1)] = w1
    b[np.searchsorted(union, key2)] = w2
    dst_of = union % size
    diff = np.bincount(dst_of, weights=np.abs(a - b), minlength=size)
    sums = np.bincount(d1, weights=w1, minlength=size)
    print(f"Weights sum to 1 over sources: min {sums.min():.6f} max {sums.max():.6f}")
    print(f"Mean over destination points of the sum of |difference|: {diff.mean():.4f} "
          f"(0 is identical, 2 is no overlap)")
    print(f"Destination points with the same sources: "
          f"{100.0 * np.mean(diff < 0.2):.1f}% within 0.2")
    return diff


def add_grid_arguments(parser):
    """Arguments describing the map grid."""
    parser.add_argument("--nx", type=int, default=1440)
    parser.add_argument("--ny", type=int, default=720)
    parser.add_argument("--west", type=float, default=-180.0)
    parser.add_argument("--east", type=float, default=180.0)
    parser.add_argument("--north", type=float, default=90.0)
    parser.add_argument("--south", type=float, default=-90.0)


def parse_args(argv):
    """Parse the command line."""
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = parser.add_subparsers(dest="command", required=True)

    cmap = sub.add_parser("map", help="Global 15 minute map from TRIP")
    cmap.add_argument("--trip-file", required=True, help="qrparm.rivseq.nc")
    cmap.add_argument("--output-dir", required=True)
    cmap.set_defaults(func=map_command)

    weights = sub.add_parser("weights", help="Weights from the LFRic mesh to the map")
    add_grid_arguments(weights)
    weights.add_argument("--source-weights-file", required=True,
                         help="A weights file with the LFRic cells as its source")
    weights.add_argument("--samples", type=int, default=48,
                         help="Sample points along each side of an LFRic cell")
    weights.add_argument("--output", required=True)
    weights.set_defaults(func=weights_command)

    check = sub.add_parser("check-weights", help="Compare two weights files")
    check.add_argument("weights")
    check.add_argument("reference")
    check.set_defaults(func=check_command)

    return parser.parse_args(argv)


def main(argv=None):
    """Entry point."""
    args = parse_args(sys.argv[1:] if argv is None else argv)
    args.func(args)


if __name__ == "__main__":
    main()
