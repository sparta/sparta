.. index:: dump particle/vtk

dump particle/vtk command
=========================

dump grid/vtk command
=====================

dump surf/vtk command
=====================

**Syntax:**


.. code-block:: SPARTA

   dump ID particle/vtk mix-ID N file args

   dump ID grid/vtk group-ID N file args

   dump ID surf/vtk group-ID N file args

* ID = user-assigned name for the dump
* particle/vtk or grid/vtk or surf/vtk = style of dump
* mix-ID = mixture ID for particle/vtk (which particles to dump)
* group-ID = grid or surface group ID for grid/vtk or surf/vtk
* N = dump every this many timesteps
* file = name of file to write dump info to
* args = list of attributes, same as for the corresponding :doc:`dump <dump>` style

**Examples:**


.. code-block:: SPARTA

   dump 1 particle/vtk all 100 dump.*.vtu id type x y z vx vy vz

   dump 2 grid/vtk all 100 tmp.grid.*.vtu id proc vol

   dump 3 surf/vtk all 100 tmp.surf.%.*.vtp id type

**Description:**

These dump styles are the VTK-format analogs of the :doc:`dump particle <dump>`, :doc:`dump grid <dump>`, and :doc:`dump surf <dump>`
styles.  They periodically write a snapshot of geometry and per-element
data in a native VTK file format that can be visualized directly in
ParaView or VisIt, without the offline conversion done by the scripts
in the tools/paraview directory.

SPARTA writes the VTK files itself, so these styles are always
available and need no VTK library.

The geometry written for each style is:

* particle/vtk = each selected particle is written as a VTK vertex (point)
* grid/vtk = each owned in-group grid cell is written as a VTK voxel (3d)   or pixel (2d) in an unstructured grid
* surf/vtk = each owned in-group surface element is written as a VTK   triangle (3d) or line (2d)

The list of attributes *args* is identical to the corresponding :doc:`dump particle <dump>`, :doc:`dump grid <dump>`, or :doc:`dump surf <dump>`
command, including *c\_ID*, *f\_ID*, *v\_name*, and custom-attribute
keywords.  Each requested attribute is written as a named VTK data
array: point data for particle/vtk, cell data for grid/vtk and
surf/vtk.

For dump particle/vtk the *x*\ , *y*\ , and *z* attributes are required;
they define the point coordinates.  Consecutive *vx vy vz* and *xs ys
zs* attributes are grouped into 3-component VTK vector arrays.

For dump grid/vtk and dump surf/vtk the element geometry (cell corner
coordinates or element vertices) is generated automatically from the
grid/surf data structures, so it does not need to be listed as an
attribute.

**File formats and names:**

The output file format is selected by the filename extension, which
must be one of these:

* .vtk = legacy VTK format, version 4.2 (single file, ASCII or binary)
* .vtp = XML PolyData (particle/vtk and surf/vtk only)
* .vtu = XML UnstructuredGrid

Point coordinates and floating-point attributes are written as 64-bit
doubles, or as 32-bit floats with the :doc:`dump\_modify <dump_modify>`
*double* keyword (see below), integer attributes as 64-bit integers.
ASCII files hold each double with the fewest digits (at most 17), and
each float with the fewest digits (at most 9), that read back as the
same value.  Binary legacy files store each value with its most significant
byte first, as the format requires.  Binary XML files hold the data
inline, base64 encoded.

SPARTA is built without zlib by default, so binary XML files are
written uncompressed.  Building with zlib reduces their size: their
data is then compressed, as VTK's own writers do by default.  With
CMake, build with ``-DBUILD_ZLIB=ON``; with the GNU Makefiles, add
``-DSPARTA_ZLIB`` to ``SPARTA_INC`` and set ``ZLIB_LIB = -lz`` in your
Makefile.machine (see `Section 2.2 <Section_start.html#start_2>`_).
Grid data typically compresses to about a fifth; particle data, with
its random positions and velocities, only to about two thirds, at
several times the cost of writing it uncompressed.
The :doc:`dump\_modify <dump_modify>` *compress* keyword turns
compression off or on per dump.

Because VTK writes one file per snapshot, the filename must contain a
"\*" wildcard, which is replaced with the timestep (see :doc:`dump <dump>`
for "\*" and padding rules).

If the filename also contains a "%" character, each processor writes
its own piece file (with "%" replaced by the processor or cluster ID)
and processor 0 writes a parallel summary file (.pvtp for .vtp pieces,
.pvtu for .vtu pieces).  This requires the XML formats; the legacy
.vtk format does not support "%".  The "%" must be in the file name,
not in a directory name, as the summary file refers to the pieces in
its own directory.  Grid cells are volumetric, so dump
grid/vtk supports only the .vtu / .pvtu (and legacy .vtk) formats, not
.vtp.

**Dump modify options:**

The :doc:`dump\_modify <dump_modify>` *binary*, *compress* and *double*
keywords are specific to these styles:


.. code-block:: SPARTA

   dump_modify ID binary yes

writes the VTK data in binary (yes) or ASCII (no, the default) form.
Binary files are smaller and much faster to write and read.


.. code-block:: SPARTA

   dump_modify ID compress no

writes binary XML data uncompressed even if SPARTA was built with zlib.


.. code-block:: SPARTA

   dump_modify ID double no

writes the point coordinates and the floating-point attributes as 32-bit
floats (Float32) instead of 64-bit doubles (Float64, the default).  This
halves their size, which helps most for particle data, which zlib
barely compresses, and matches the precision visualization programs
use internally.  A float holds about 7 significant digits, and
magnitudes from about 1e-38 to 3e38: smaller values become 0, larger
ones infinity.  SPARTA warns if Float32 resolves the coordinates more
coarsely than 1e-6 of the simulation box, which happens for a small box
far from the origin.

For dump grid/vtk the :doc:`dump\_modify <dump_modify>` *macro*
keyword writes the cells of the macro grid instead of the grid cells,
as for :doc:`dump grid <dump>`, see the :doc:`adapt\_macro
<adapt_macro>` command.

For dump particle/vtk the :doc:`dump\_modify <dump_modify>` *region* and
*thresh* keywords are also supported, exactly as for :doc:`dump particle <dump>`, to restrict which particles are written.

**Restrictions:**

The legacy .vtk format stores the cell lists as 32-bit integers, so a
legacy file can hold at most about 2 billion points or cell list
entries; use an XML format for larger meshes.

A snapshot with no particles, grid cells or surface elements still
lists its data arrays, so a time series keeps them in ParaView.  The
exception is an ASCII legacy file: VTK's reader drops all arrays of an
empty mesh from it, so use binary or an XML format if snapshots can be
empty, e.g. a particle dump on step 0 before any particle is inserted.

For dump grid/vtk, split grid cells (cells cut by a surface into
multiple sub-cells) are written as multiple VTK cells that share the
same bounding box, since each sub-cell occupies the same box as its
parent.  These coincident voxels/pixels overlap in a viewer; use the
per-cell data (e.g. vol or a per-sub-cell compute) to distinguish
them, or restrict the dump to a grid group that excludes split cells.

Dump particle/vtk and dump surf/vtk do not support string attributes.
Dump grid/vtk writes the *idstr* attribute as a VTK string array.

**Related commands:**

:doc:`dump <dump>`, :doc:`dump\_modify <dump_modify>`, :doc:`dump image <dump_image>`

**Default:**

binary no (ASCII), compress yes if SPARTA was built with zlib, double
yes (Float64), macro no for dump grid/vtk.


.. _sws: https://sparta.github.io
.. _sd: Manual.html
.. _sc: Section_commands.html
