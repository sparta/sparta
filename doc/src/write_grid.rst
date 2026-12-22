.. index:: write\_grid

write\_grid command
===================

**Syntax:**


.. code-block:: SPARTA

   write_grid filename keyword arg ...

* filename = name of file to write grid info to
* zero or more keyword/args pairs may be appended
* keyword = *custom* or *macro*
  
  .. parsed-literal::
  
       custom arg = name
         name = name of custom per-surf vector or array
       macro arg = yes or no



**Examples:**


.. code-block:: SPARTA

   write_grid data.grid
   write_grid data.grid custom flags
   write_grid macro.grid macro yes

**Description:**

Write a grid file in text format listing the grid cell IDs in the
current hierarchical grid.  See the :doc:`read\_grid <read_grid>` and
:doc:`create\_grid <create_grid>` commands, as well as `Section 6.8 <Section_howto.html#howto_8>`_ of the manual for a definition of
hierarchical grids and grid cell IDs as used by SPARTA.  Note that if
the grid is hierarchical, grid cell IDs are not simply numbered from 1
to N.  They also encode the cell's logical position within the grid
hierarchy.

The file is in the following format which is the same as the input
file used by the :doc:`read\_grid <read_grid>` command.  Thus the file
can be used to start a subsequent simulation with the same grid
topology.


.. parsed-literal::

   Description line

   N cells
   M levels
   n1 n2 n3 level-1
   n1 n2 n3 level-2
   ...
   n1 n2 n3 level-M

   Cells

   id1 (custom1a) (custom1b) ...
   id2 (custom2a) (custom2b) ...
   ...
   idN (customNa) (customNb) ...

The file begins with an arbitrary description line followed by zero or
more blank lines.  The header section of the file then lists the
number of grid cells N and the number of levels M in the hierarchical
grid.  For each level the n1, n2, n3 values give the size of the
sub-grid that parent cells (one level lower) are sub-divided into at
this level.  The lines in the header section can be in any order
except the the number of levels M must appear before any of the
level-\* lines.  A blank line ends the header section.

The Cells section of the file lists all the grid cell IDs, one per
line.  They may be in arbitrary order, particularly if the file is
written in parallel, where each processor contributes a subset of the
grid cell IDs.

If the optional *custom* keyword is specified along with the *name* of
a custom per-grid vector or array, then the per-grid values for that
vector or array are added following the grid cell ID.  A per-grid
vector is a single value per grid cell; a per-grid array is 1 or more
values per grid cell, depending on how it was defined.  If the
*custom* keyword is used multiple times, then the value(s) for each
*name* are appended in the order the *custom* keywords are specified.

If the optional *macro* keyword is set to *yes*\ , the cells of the
macro grid are written instead of the child cells of the grid, see
the :doc:`adapt\_macro <adapt_macro>` command.  The file has the same
format and can be read by the :doc:`read\_grid <read_grid>` command,
or converted by the grid2paraview tool, to visualize the macro grid
together with output of the :doc:`dump grid <dump>` command which used
the *macro* keyword of the :doc:`dump\_modify <dump_modify>` command.
The *macro* and *custom* keywords cannot be used together.

**Restrictions:** none

**Related commands:**

:doc:`read\_grid <read_grid>`, :doc:`create\_grid <create_grid>`

**Default:**

The default is macro = no.


.. _sws: https://sparta.github.io
.. _sd: Manual.html
.. _sc: Section_commands.html
