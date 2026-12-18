"""Read back the files of the VTK dump styles with VTK's own readers.

Runs SPARTA on a 2d (circle) and a 3d (sphere) input that write every
VTK dump style (particle/vtk, grid/vtk, surf/vtk) in every format
(legacy .vtk, XML .vtu/.vtp, '%' pieces with a .pvtu/.pvtp summary) and
encoding (ASCII, binary, zlib compressed or not, Float64 or with
"dump_modify double no" Float32), plus text dumps of the same
attributes and the geometry at full precision.  Each VTK file is
loaded with VTK's readers (the "vtk" Python package) and must read
without errors or warnings; its points, cell types and corners and all
of its data arrays must equal the text dumps bit for bit (Float32 ones
the text values rounded to float).  Empty meshes
(no particles yet at step 0, an empty grid and surf group) must keep
their arrays, except in legacy ASCII files, where VTK's reader drops
them (dump_vtk.rst says so).

Usage:
  python3 vtk_readback.py --spa "mpiexec -np 4 /path/to/spa_mpi" \\
      --nprocs 4 --data /path/to/sparta/examples/vtk --workdir DIR [--zlib]

--nprocs is the rank count of the --spa command; --zlib says that SPARTA
was built with zlib, so binary XML files must be compressed unless a
dump turns it off.  The input data (species, collision and surface
files) come from --data; all output goes to --workdir.  Prints "passed;
no failures" and exits with 0 if every check passes, else lists the
failures, prints "FAILED" and exits with 1.
"""

import argparse
import collections
import os
import shlex
import shutil
import struct
import subprocess
import sys

import vtk

STEPS = (0, 100, 200)
EMPTY_ID = 1000000000      # a surf ID no surf element has

# ----------------------------------------------------------------------
# the inputs

COMMON_2D = """
seed        12345
dimension   2
global      gridcut 0.0 comm/sort yes
boundary    o r p
create_box  0 10 0 10 -0.5 0.5
create_grid 20 20 1
balance_grid rcb cell
global      nrho 1.0 fnum 0.001
species     air.species N O
mixture     air N O vstream 100.0 0 0
read_surf   data.circle
"""

COMMON_3D = """
seed        12345
dimension   3
global      gridcut 0.1 comm/sort yes
boundary    o r r
create_box  -2 2 -2 2 -2 2
create_grid 20 20 20
balance_grid rcb cell
global      nrho 1.0 fnum 0.0005
species     air.species N O
mixture     air N O vstream 100.0 0 0
read_surf   data.sphere
"""

REST = """
surf_collide 1 diffuse 300.0 0.0
surf_modify all collide 1
collide     vss air air.vss
fix         in emit/face air xlo twopass
timestep    0.0001

region      far block {far} INF INF INF INF
group       gnone grid region far all
group       snone surf id > {empty}

compute     g grid all air n nrho
compute     s surf all air n press
fix         s ave/surf all 1 100 100 c_s[*]
"""

PARTICLE_ATTRS = "id type proc x y z vx vy vz"
GRID_ATTRS = "id idstr proc vol c_g[*]"
SURF_ATTRS = "id type f_s[*]"

# the geometry each VTK dump writes as points, added to its text dump

GRID_GEOM = {2: "xlo ylo xhi yhi", 3: "xlo ylo zlo xhi yhi zhi"}
SURF_GEOM = {2: "v1x v1y v2x v2y",
             3: "v1x v1y v1z v2x v2y v2z v3x v3y v3z"}


def variants(style, nprocs, zlib):
    """(name, file name pattern, dump_modify args, compressed) of each
    VTK dump of a style; '*' and '%' as in the dump command"""
    exts = ["vtk", "vtu"] + (["vtp"] if style != "grid" else [])
    out = []
    for ext in exts:
        for binary in ("no", "yes"):
            name = "%s.%s" % (ext, "bin" if binary == "yes" else "ascii")
            compressed = zlib and binary == "yes" and ext != "vtk"
            out.append((name, "*." + ext, ["binary", binary], compressed))
            if compressed:
                out.append((name + ".nocomp", "*." + ext,
                            ["binary", binary, "compress", "no"], False))
    xml = [e for e in exts if e != "vtk"]
    for ext in xml:
        out.append(("pieces.%s.ascii" % ext, "%.*." + ext,
                    ["binary", "no"], False))
        out.append(("pieces.%s.bin" % ext, "%.*." + ext,
                    ["binary", "yes"], zlib))

    # Float32: both legacy encodings, ASCII and binary XML, and the types
    # a summary declares for its pieces

    single = ["double", "no"]
    out.append(("vtk.ascii.single", "*.vtk", ["binary", "no"] + single, False))
    out.append(("vtk.bin.single", "*.vtk", ["binary", "yes"] + single, False))
    out.append(("%s.ascii.single" % xml[0], "*." + xml[0],
                ["binary", "no"] + single, False))
    for ext in xml:
        out.append(("%s.bin.single" % ext, "*." + ext,
                    ["binary", "yes"] + single, zlib))
    out.append(("pieces.%s.bin.single" % xml[0], "%.*." + xml[0],
                ["binary", "yes"] + single, zlib))
    if nprocs >= 2:
        out.append(("nfile2.%s" % xml[0], "%.*." + xml[0],
                    ["binary", "yes", "nfile", "2", "pad", "6"], zlib))
    return out


def write_input(dim, nprocs, zlib):
    """the input text and the list of VTK dumps it writes, as dicts"""
    lines = [COMMON_2D if dim == 2 else COMMON_3D,
             REST.format(far="100 101", empty=EMPTY_ID)]
    dumps = []
    every = STEPS[1] - STEPS[0]
    ndump = 0

    def dump(style, group, attrs, name, pattern, modify, compressed):
        nonlocal ndump
        ndump += 1
        prefix = "tmp.%dd.%s.%s.%s." % (dim, style, group, name)
        lines.append("dump d%d %s/vtk %s %d %s %s" %
                     (ndump, style, group, every, prefix + pattern, attrs))
        lines.append("dump_modify d%d %s" % (ndump, " ".join(modify)))
        opts = dict(zip(modify[::2], modify[1::2]))
        dumps.append(dict(style=style, group=group, attrs=attrs.split(),
                          prefix=prefix, pattern=pattern,
                          legacy=pattern.endswith(".vtk"),
                          binary=opts["binary"] == "yes",
                          compressed=compressed,
                          pad="pad" in opts,
                          single=opts.get("double") == "no"))

    for style, groups, attrs in (
            ("particle", ["air"], PARTICLE_ATTRS),
            ("grid", ["all", "gnone"], GRID_ATTRS),
            ("surf", ["all", "snone"], SURF_ATTRS)):
        for group in groups:
            for name, pattern, modify, compressed in \
                    variants(style, nprocs, zlib):
                if group in ("gnone", "snone") and name.startswith("nfile"):
                    continue
                dump(style, group, attrs, name, pattern, modify, compressed)

    # text dumps of the same attributes plus the geometry at %.17g

    refs = (("particle", "air", PARTICLE_ATTRS),
            ("grid", "all", GRID_ATTRS + " " + GRID_GEOM[dim]),
            ("surf", "all", SURF_ATTRS + " " + SURF_GEOM[dim]))
    for style, group, attrs in refs:
        ndump += 1
        lines.append("dump d%d %s %s %d tmp.%dd.ref.%s.*.txt %s" %
                     (ndump, style, group, every, dim, style, attrs))
        lines.append('dump_modify d%d format float %%.17g' % ndump)

    lines.append("stats %d" % every)
    lines.append("run %d" % STEPS[-1])
    return "\n".join(lines) + "\n", dumps


# ----------------------------------------------------------------------
# the text dumps

def read_text_dump(path):
    """columns and rows of a single-snapshot text dump"""
    with open(path) as f:
        lines = f.read().splitlines()
    for k, line in enumerate(lines):
        words = line.split()
        if len(words) > 2 and words[0] == "ITEM:" and \
                words[1] in ("ATOMS", "PARTICLES", "CELLS", "SURFS"):
            columns = words[2:]
            rows = [l.split() for l in lines[k + 1:] if l.strip()]
            return columns, rows
    raise RuntimeError("no data section in " + path)


def text_value(word):
    try:
        return int(word)
    except ValueError:
        pass
    try:
        return float(word)
    except ValueError:
        return word


def reference(workdir, dim, style, step):
    """columns and rows (as dicts) of the text dump of a style at a step"""
    columns, rows = read_text_dump(
        os.path.join(workdir, "tmp.%dd.ref.%s.%d.txt" % (dim, style, step)))
    return columns, [dict(zip(columns, (text_value(w) for w in row)))
                     for row in rows]


# ----------------------------------------------------------------------
# the VTK files

def read_vtk(path, legacy):
    """the dataset of a VTK file and VTK's error and warning output"""
    window = vtk.vtkStringOutputWindow()
    vtk.vtkOutputWindow.SetInstance(window)
    if legacy:
        reader = vtk.vtkGenericDataObjectReader()
    else:
        reader = vtk.vtkXMLGenericDataObjectReader()
    reader.SetFileName(path)
    reader.Update()
    output = reader.GetOutput() if legacy else reader.GetOutputDataObject(0)
    return output, window.GetOutput().strip()


def only_no_points_warnings(messages):
    """VTK's legacy reader warns "No points read!" for an empty ASCII
    file (the documented loss of its arrays); anything else counts"""
    blocks = [b.strip() for b in messages.split("Warning:") if b.strip()]
    return not messages.lstrip().startswith("ERROR") and \
        "ERROR" not in messages and \
        all(b.endswith("No points read!") for b in blocks)


def array_values(array, k):
    """value of tuple k of a VTK array: a number, a tuple or a string"""
    if isinstance(array, vtk.vtkStringArray):
        return array.GetValue(k)
    tup = array.GetTuple(k)
    if array.GetDataType() not in (vtk.VTK_DOUBLE, vtk.VTK_FLOAT):
        tup = tuple(int(v) for v in tup)
    return tup[0] if len(tup) == 1 else tup


def expected_arrays(style, attrs, columns):
    """VTK array name -> (text columns, kind) of a dump"""
    names = []
    for a in attrs:
        if a.endswith("[*]"):
            base = a[:-3] + "["
            names += [c for c in columns if c.startswith(base)]
        else:
            names.append(a)
    arrays = {}
    k = 0
    while k < len(names):
        n = names[k]
        if style == "particle" and n in ("x", "y", "z"):
            k += 1
            continue
        if style == "particle" and names[k:k + 3] == ["vx", "vy", "vz"]:
            arrays["v"] = ["vx", "vy", "vz"]
            k += 3
            continue
        arrays[n] = [n]
        k += 1
    return arrays


def corners(style, dim, row):
    """the expected corner points of the cell of a text dump row"""
    if style == "particle":
        return [(row["x"], row["y"], row["z"])]
    if style == "surf":
        n = 3 if dim == 3 else 2
        return [(row["v%dx" % i], row["v%dy" % i],
                 row["v%dz" % i] if dim == 3 else 0.0)
                for i in range(1, n + 1)]
    xs = (row["xlo"], row["xhi"])
    ys = (row["ylo"], row["yhi"])
    if dim == 2:
        return [(xs[0], ys[0], 0.0), (xs[1], ys[0], 0.0),
                (xs[0], ys[1], 0.0), (xs[1], ys[1], 0.0)]
    zs = (row["zlo"], row["zhi"])
    return [(xs[i], ys[j], zs[k]) for k in (0, 1) for j in (0, 1)
            for i in (0, 1)]


# integer and string attributes; every other one is a double

INT_ATTRS = ("id", "type", "proc")
STRING_ATTRS = ("idstr",)


def real_type(single):
    return vtk.VTK_FLOAT if single else vtk.VTK_DOUBLE


def to_float(value):
    """a double rounded to the nearest float, as SPARTA writes Float32"""
    if isinstance(value, tuple):
        return tuple(to_float(v) for v in value)
    return struct.unpack("f", struct.pack("f", value))[0]


def array_type_ok(name, array, single):
    if name in STRING_ATTRS:
        return isinstance(array, vtk.vtkStringArray)
    if isinstance(array, vtk.vtkStringArray):
        return False
    if name in INT_ATTRS:
        return array.GetDataTypeSize() == 8 and array.GetDataType() in (
            vtk.VTK_LONG, vtk.VTK_LONG_LONG, vtk.VTK_ID_TYPE)
    return array.GetDataType() == real_type(single)


def dataset_class(style, path):
    """the VTK dataset class a file of a style must read as"""
    if path.endswith("vtp") or (style == "particle" and
                                path.endswith(".vtk")):
        return vtk.vtkPolyData
    return vtk.vtkUnstructuredGrid


CORNERS = {("particle", 2): 1, ("particle", 3): 1, ("grid", 2): 4,
           ("grid", 3): 8, ("surf", 2): 2, ("surf", 3): 3}

CELL_TYPE = {("particle", 2): vtk.VTK_VERTEX, ("particle", 3): vtk.VTK_VERTEX,
             ("grid", 2): vtk.VTK_PIXEL, ("grid", 3): vtk.VTK_VOXEL,
             ("surf", 2): vtk.VTK_LINE, ("surf", 3): vtk.VTK_TRIANGLE}


def check_file(path, d, dim, step, columns, rows, fail, piece=False):
    """compare one VTK file (or summary) with the text dump rows; for a
    piece of a summary only check its structure and arrays"""
    if not os.path.isfile(path):
        fail("%s: missing" % path)
        return
    ds, messages = read_vtk(path, d["legacy"])
    if d["group"] in ("gnone", "snone"):
        rows = []
    lossy = d["legacy"] and not d["binary"]
    if messages and not (lossy and only_no_points_warnings(messages)):
        fail("%s: VTK reports: %s" % (path, messages[:500]))
    cls = dataset_class(d["style"], path)
    if not isinstance(ds, cls):
        fail("%s: read as %s, expected %s" %
             (path, ds.GetClassName() if ds is not None else None,
              cls.__name__))
        return

    if d["style"] == "particle":
        location, other = ds.GetPointData(), ds.GetCellData()
    else:
        location, other = ds.GetCellData(), ds.GetPointData()
    expected = expected_arrays(d["style"], d["attrs"], columns)
    names = sorted(expected)

    # arrays: names, types, location; an empty legacy ASCII file may lose
    # all of them

    present = {location.GetAbstractArray(k).GetName(): k
               for k in range(location.GetNumberOfArrays())}
    if set(present) != set(expected) and \
            not (lossy and ds.GetNumberOfCells() == 0 and not present):
        fail("%s: arrays %s, expected %s" %
             (path, sorted(present), sorted(expected)))
        return
    for n in present:
        if not array_type_ok(n, location.GetAbstractArray(present[n]),
                             d["single"]):
            fail("%s: array %s has type %s" % (
                path, n, location.GetAbstractArray(present[n]).GetClassName()))
            return
    if other.GetNumberOfArrays():
        fail("%s: arrays on the %s" % (path, "cells" if d["style"] ==
                                        "particle" else "points"))
        return

    ncorner = CORNERS[(d["style"], dim)]
    if ds.GetNumberOfPoints() != ncorner * ds.GetNumberOfCells():
        fail("%s: %d points for %d cells" %
             (path, ds.GetNumberOfPoints(), ds.GetNumberOfCells()))
        return
    if ds.GetNumberOfPoints() and \
            ds.GetPoints().GetDataType() != real_type(d["single"]):
        fail("%s: points are not %s" %
             (path, "Float32" if d["single"] else "Float64"))
    if piece:
        return
    if ds.GetNumberOfCells() != len(rows):
        fail("%s: %d cells, the text dump has %d" %
             (path, ds.GetNumberOfCells(), len(rows)))
        return
    if not rows:
        return

    # one record per cell: ID, corners, array values; particle IDs are
    # random and may repeat, so compare the records as multisets

    celltype = CELL_TYPE[(d["style"], dim)]
    arrays = [location.GetAbstractArray(present[n]) for n in names]
    points = ds.GetPoints()
    pids = vtk.vtkIdList()
    got = collections.Counter()
    for c in range(ds.GetNumberOfCells()):
        if ds.GetCellType(c) != celltype:
            fail("%s: cell %d has type %d" % (path, c, ds.GetCellType(c)))
            return
        ds.GetCellPoints(c, pids)
        got[(tuple(points.GetPoint(pids.GetId(k))
                   for k in range(pids.GetNumberOfIds())),
             tuple(array_values(a, c) for a in arrays))] += 1

    want = collections.Counter()
    for row in rows:
        values = []
        for n in names:
            cols = expected[n]
            v = row[cols[0]] if len(cols) == 1 else \
                tuple(row[col] for col in cols)
            if n in STRING_ATTRS:
                v = str(v)
            elif n not in INT_ATTRS and d["single"]:
                v = to_float(v)
            values.append(v)
        expect = corners(d["style"], dim, row)
        if d["single"]:
            expect = [to_float(p) for p in expect]
        want[(tuple(expect), tuple(values))] += 1

    if got != want:
        extra = list((got - want).elements())[:2]
        missing = list((want - got).elements())[:2]
        fail("%s: cells differ from the text dump at step %d; arrays %s; "
             "in VTK only: %s; in the text dump only: %s" %
             (path, step, names, extra, missing))


def check_compressed(path, d, fail):
    """an XML file names the zlib compressor iff it is compressed"""
    if d["legacy"] or not os.path.isfile(path):
        return
    with open(path, "rb") as f:
        head = f.read(400)
    named = b'compressor="vtkZLibDataCompressor"' in head
    if named != d["compressed"]:
        fail("%s: %s" % (path, "not compressed" if d["compressed"]
                         else "compressed"))


def summary_pieces(path):
    """the piece files a .pvtu/.pvtp summary lists"""
    pieces = []
    with open(path) as f:
        for line in f:
            if "<Piece Source=" in line:
                pieces.append(line.split('"')[1])
    return pieces


def check_dump(workdir, d, dim, nprocs, fail):
    for step in STEPS:
        path = os.path.join(workdir, "tmp.%dd.ref.%s.%d.txt" %
                            (dim, d["style"], step))
        if not os.path.isfile(path):
            fail("%s: missing" % path)
            continue
        columns, rows = reference(workdir, dim, d["style"], step)
        stamp = "%06d" % step if d["pad"] else "%d" % step
        pattern = d["prefix"] + d["pattern"].replace("*", stamp)
        if "%" not in pattern:
            path = os.path.join(workdir, pattern)
            check_compressed(path, d, fail)
            check_file(path, d, dim, step, columns, rows, fail)
            continue

        # the summary must list the piece of every file-writing proc;
        # each piece is checked alone, the data through the summary

        summary = pattern.replace("%", "")
        summary = os.path.join(workdir, summary[:summary.rfind(".") + 1] +
                               "p" + summary[summary.rfind(".") + 1:])
        if not os.path.isfile(summary):
            fail("%s: missing" % summary)
            continue
        pieces = summary_pieces(summary)
        names = [os.path.basename(pattern.replace("%", str(p)))
                 for p in range(len(pieces))]
        if pieces != names or not pieces or \
                (not d["pad"] and len(pieces) != nprocs):
            fail("%s: lists pieces %s" % (summary, pieces))
        for piece in pieces:
            path = os.path.join(workdir, piece)
            check_compressed(path, d, fail)
            check_file(path, d, dim, step, columns, rows, fail, piece=True)
        check_file(summary, d, dim, step, columns, rows, fail)


# ----------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    parser.add_argument("--spa", required=True,
                        help="command that runs SPARTA, with mpiexec")
    parser.add_argument("--nprocs", type=int, required=True,
                        help="number of MPI ranks of --spa")
    parser.add_argument("--data", required=True,
                        help="examples/vtk: species, vss and surf files")
    parser.add_argument("--workdir", required=True,
                        help="directory for the input and output files")
    parser.add_argument("--zlib", action="store_true",
                        help="SPARTA was built with zlib")
    args = parser.parse_args()

    print("VTK", vtk.vtkVersion.GetVTKVersion())
    failures = []

    def fail(message):
        failures.append(message)
        print("ERROR:", message)

    if os.path.isdir(args.workdir):
        shutil.rmtree(args.workdir)
    os.makedirs(args.workdir)
    for f in ("air.species", "air.vss", "data.circle", "data.sphere"):
        shutil.copy(os.path.join(args.data, f), args.workdir)

    for dim in (2, 3):
        text, dumps = write_input(dim, args.nprocs, args.zlib)
        infile = "in.readback.%dd" % dim
        with open(os.path.join(args.workdir, infile), "w") as f:
            f.write(text)
        command = shlex.split(args.spa) + ["-in", infile, "-log",
                                      "log.readback.%dd" % dim]
        print("running", " ".join(command))
        run = subprocess.run(command, cwd=args.workdir)
        if run.returncode:
            fail("SPARTA stopped with exit code %d on %s" %
                 (run.returncode, infile))
            continue
        for d in dumps:
            check_dump(args.workdir, d, dim, args.nprocs, fail)
        print("%dd: checked %d VTK dumps at steps %s" %
              (dim, len(dumps), ", ".join(str(s) for s in STEPS)))

    if failures:
        print("%d failures" % len(failures))
        print("FAILED")
        sys.exit(1)
    print("passed;no failures")


if __name__ == "__main__":
    main()
