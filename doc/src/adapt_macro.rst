.. index:: adapt\_macro

adapt\_macro command
====================

**Syntax:**


.. code-block:: SPARTA

   adapt_macro group-ID action1 action2 style args ... keyword args ...

* group-ID = group ID of grid cells whose macro cells adaptation will be attempted on
* action1 = *refine* or *coarsen*
* action2 = *coarsen* or *refine*\ , optional
* style = *value* or *variation*

.. parsed-literal::

     value args = c_ID[N]/f_ID[N] rvalue cvalue
       c_ID = ID of a compute that calculates a per grid vector, use values from vector
       c_ID[N] = ID of a compute that calculates a per grid array, use values from Nth column of array
       f_ID = ID of a fix ave/grid that calculates a per grid vector, use vector
       f_ID[N] = ID of a fix ave/grid that calculates a per grid array, use Nth column of array
       rvalue = threshold in value for refinement
       cvalue = threshold in value for coarsening
     variation args = c_ID[N]/f_ID[N] rtol atol c_ID[N]/f_ID[N] rtol atol ...
       c_ID,c_ID[N],f_ID,f_ID[N] = same as for style *value*
       rtol = relative tolerance (unitless)
       atol = absolute tolerance (units of the value)

* zero or more keyword/args pairs may be appended
* keyword = *iterate* or *maxlevel* or *minlevel* or *thresh* or *combine* or *noise* or *region* or *file*

.. parsed-literal::

     iterate arg = niterate
       niterate = number of iterations of action loop
     maxlevel arg = Nmax
       Nmax = do not refine to create macro cells at a level > Nmax
     minlevel arg = Nmin
       Nmin = do not coarsen to create macro cells at a level < Nmin
     thresh args = rdecide cdecide
       rdecide = less or more = refine when value is less or more than rvalue
       cdecide = less or more = coarsen when value is less or more than cvalue
     combine arg = sum or min or max = how to combine child values into parent value
     noise args = c_ID[N]/f_ID[N] k
       c_ID[N],f_ID[N] = value which is the particle count of a cell
       k = multiple of the statistical noise allowed as tolerance
     region args = regID rflag
       regID = ID of region that macro cells must be inside to be eligible for adaptation
       rflag = all or one or center = what portion of macro cell must be inside
     file arg = filename
       filename = name of file to write out with new macro grid info

**Examples:**


.. code-block:: SPARTA

   adapt_macro all coarsen variation f_ave[2] 0.05 0.0 iterate 5
   adapt_macro all coarsen refine variation f_ave[2] 0.05 0.0 f_ave[6] 0.02 1.0
   adapt_macro all coarsen value c_1[1] 0.0 20.0 thresh more less combine min
   adapt_macro all coarsen variation f_ave[2] 0.05 0.0 noise f_ave[1] 2.0 file macro.grid

**Description:**

This command adapts the macro grid, before or between simulations.
The macro grid can also be adapted on the fly as a simulation runs by
using the :doc:`fix adapt/macro <fix_adapt_macro>` command.

The macro grid is a coarser grid which is overlaid on the hierarchical
grid used by SPARTA to move particles and perform collisions, also
called the collision grid below.  Each cell of the macro grid is a
child or parent cell of the hierarchical grid and contains one or more
child cells of the collision grid.  The macro grid is used to output
per-grid quantities on fewer cells than the collision grid has, via
the *macro* keyword of the :doc:`dump\_modify <dump_modify>` command
for :doc:`dump grid <dump>` and :doc:`dump grid/vtk <dump_vtk>`, and
of the :doc:`write\_grid <write_grid>` command.  This is useful for simulations where very small cells are
needed to resolve collisions, e.g. in regions with high density, but
where flow quantities vary on a much larger length scale.  Particle
moves and collisions are unchanged, they are always performed on the
collision grid.

There is one macro grid per simulation.  Initially every child cell of
the collision grid is its own macro cell.  Then the macro grid matches
the collision grid and output written via the macro grid is identical
to the output without it.  This command coarsens the macro grid by
merging macro cells into their parent cell, or refines it by splitting
a macro cell into its child cells.  The collision grid is not changed.

The values of a macro cell are calculated from the summed tallies of
all child cells of the collision grid inside it, as if the macro cell
were a single grid cell.  For example the number density of a macro
cell is the number of particles in all its child cells divided by the
summed flow volume of the child cells, and its temperature is computed
from the summed kinetic energy and particle counts.  Thus the totals
of extensive quantities, such as the number of molecules or the mass
and momentum in the flow volume, are the same as summed over the
collision grid.  If the child cells of a macro cell have different
weights, as set by the *weight* keyword of the :doc:`global <global>`
command, the tallies of each child cell are scaled by its weight
divided by a reference weight before they are summed.  The reference
weight is the flow-volume weighted mean of the cell weights.  This
makes particle counts in the macro cell counts at the reference weight,
and leaves densities and other physical quantities unchanged.  Note
that a raw particle count, e.g. the *n* value of the :doc:`compute grid
<compute_grid>` command, is then not an integer for such a macro cell.

Values of the :doc:`compute thermal/grid <compute_thermal_grid>`,
:doc:`compute pflux/grid <compute_pflux_grid>`, and :doc:`compute
eflux/grid <compute_eflux_grid>` commands are moments about the mean
velocity of the whole macro cell.  If the flow velocity varies across
the macro cell, they include this variation, e.g. the temperature of
the macro cell is higher than the mean temperature of its child cells.
The :doc:`compute sonine/grid <compute_sonine_grid>` command tallies
moments about the mean velocity of each child cell, so its values for a
macro cell are approximate if the flow velocity varies across it.  The
*variation* style keeps such velocity gradients unmerged when the flow
velocity is one of its values.

A compute has no values for child cells which are not in its grid group,
and a :doc:`fix ave/grid <fix_ave_grid>` command none for child cells
which are not in its grid group or in the grid group of the compute it
averages, and for child cells which were created since its last output,
e.g. by the :doc:`fix adapt <fix_adapt>` command; it outputs zero for
them.  Such child cells are left out of the values of this compute or fix
for their macro cell, which are then calculated from its other child
cells, so densities are not diluted.  Values of other computes and fix
ave/grid commands still include them.  If no child cell of a macro cell
has values, the values of the macro cell are zero, as for the child
cells.  Thus a raw particle count of such a macro cell only counts its
child cells with values.  Macro cells which contain child cells created
since the last output are not coarsened or refined by this command until
the next output.  Macro cells are also not coarsened or refined if the
macro cell or one of its candidate child macro cells has no values, e.g.
because all its child cells are outside the grid group of the compute or
fix.  A child cell created in the middle of the averaging of a fix
ave/grid command contributes fewer samples than the other cells to its
next output, which the fix does not account for.  For accurate values,
adapt the grid on timesteps the fix produces output, and use its *ave
one* setting.  On a steady flow without grid adaptation, running
averages converge the macro grid faster, as described for the :doc:`fix
adapt/macro <fix_adapt_macro>` command.

Child cells of the collision grid which contain surface elements,
which includes split cells and their sub cells, are always their own
macro cell.  They are never merged with other cells.  Thus the macro
grid resolves the geometry the same as the collision grid does.

A parent cell can only become a macro cell if all child cells of the
collision grid inside it are eligible: they must not contain surface
elements, must be in the grid group *group-ID*\ , and their macro cells
must be children of the parent cell.  Likewise a macro cell can only be
refined if all its child cells are in the grid group.  Coarsening
never creates macro cells at a level lower than *minlevel*\ , and
refining never creates macro cells at a level higher than *maxlevel*\ ,
or than the level of the collision grid.

If the collision grid is refined or coarsened, by the
:doc:`adapt\_grid <adapt_grid>` or :doc:`fix adapt <fix_adapt>`
commands, the macro grid is kept.  When a child cell is refined, its
new child cells stay in its macro cell.  If the refined cell was its
own macro cell, that macro cell keeps its box and now contains the new
child cells, so refining the collision grid does not refine the macro
grid.  Use the *refine* action of this command or of the :doc:`fix
adapt/macro <fix_adapt_macro>` command to refine the macro grid as
well.  When child cells are coarsened into their parent cell, the new
child cell stays in the macro cell of the old child cells if it is
coarser than the new cell, else it is its own macro cell.  Cells with
surface elements are always their own macro cell, as described above.
Macro cells that cannot be kept, e.g. because one of their child cells
now contains surface elements after surfaces were moved, are reset to
their child cells with a warning.  The macro grid is stored in a custom per-grid
integer vector named *macro\_level*\ , see the :doc:`custom <custom>`
command.  It is created by this command or when the :doc:`fix
adapt/macro <fix_adapt_macro>` command is defined, migrates with grid
cells when they are
rebalanced, and is stored in :doc:`restart files <write_restart>`, so
that a simulation restarted from a restart file uses the same macro
grid.

----------

The *action1* and *action2* values determine the operations which are
performed on the macro grid.  If only *action1* is specified, only
that operation is performed.  If both are specified, then both
operations are performed, and macro cells changed by *action1* are not
changed by *action2*\ .  The operations are performed *niterate* times
as set by the *iterate* keyword, or until no macro cell is changed.

The *value* style uses a single per-grid value.  The value must be
computed by a compute or by a :doc:`fix ave/grid <fix_ave_grid>`
command whose values are post-processed per-grid tallies, e.g. the
:doc:`compute grid <compute_grid>`, :doc:`compute thermal/grid
<compute_thermal_grid>`, :doc:`compute eflux/grid
<compute_eflux_grid>`, :doc:`compute pflux/grid <compute_pflux_grid>`,
:doc:`compute sonine/grid <compute_sonine_grid>`, or :doc:`compute
tvib/grid <compute_tvib_grid>` commands.  This is because the value is
re-evaluated for candidate macro cells from their summed tallies.

For refinement, the value of a multi-cell macro cell is compared to
*rvalue*\ .  If it is larger (by default) the macro cell is refined
into its child cells.  For coarsening, the values of the child macro
cells of a parent cell are combined into a single value, as set by the
*combine* keyword.  If the combined value is smaller (by default) than
*cvalue*\ , the child macro cells are merged into the parent cell.  The
*thresh* keyword can reverse the sense of the comparisons.

The *variation* style uses one or more per-grid values, each with a
relative and absolute tolerance.  The same kinds of values as for the
*value* style can be used.  Each value is evaluated for the parent
cell and for its child macro cells.  A value of a child macro cell
agrees with the value of the parent cell if

.. math::

   |f_c - f_p| \le \max(rtol \cdot |f_p|, atol)

For coarsening, the child macro cells are merged into the parent cell
if all values of all child macro cells agree with the parent cell.
For refinement, a macro cell is refined into its children if any value
of any child does not agree with the macro cell.

The *noise* keyword can be used with the *variation* style to account
for the statistical noise of the values.  It specifies a value which
is the number of particles in a cell, e.g. the *n* value of the
:doc:`compute grid <compute_grid>` command averaged by a :doc:`fix
ave/grid <fix_ave_grid>` command, and a factor *k*\ .  The tolerance
of each child value is then increased to

.. math::

   \max(rtol \cdot |f_p|, atol, k \cdot |f_c| / \sqrt{N_c})

where :math:`N_c` is the number of particles sampled in the child
macro cell, i.e. its particle count times the number of samples the
fix ave/grid command averaged over.  This prevents merged macro cells
from being refined, or child macro cells from not being merged,
because of noise alone.  The estimate assumes the samples are
independent.  Samples on consecutive timesteps are not, if particles
need several timesteps to cross a cell, and the noise is then larger
than estimated.  Sampling every few timesteps, via the *Nevery*
argument of the fix ave/grid command, avoids this.

----------

The *region* keyword limits adaptation to macro cells which are inside
a region, with the same *rflag* settings as for the :doc:`adapt\_grid
<adapt_grid>` command.  For coarsening the parent cell, for refinement
the macro cell being refined must be inside the region.

The *file* keyword writes the macro grid to a file in the format of
the :doc:`write\_grid <write_grid>` command if any macro cell was
changed, see the *macro* keyword of that command.  If the filename
includes a "\*" character, it is replaced by the current timestep.
This is useful for the :doc:`fix adapt/macro <fix_adapt_macro>`
command, if you wish to write out the macro grid each time it changes.

After the adaptation, this command prints the number of macro cells
which were refined and coarsened and the number of macro cells in the
macro grid.

**Restrictions:**

This command can only be used after the grid has been created by the
:doc:`create\_grid <create_grid>`, :doc:`read\_grid <read_grid>`, or
:doc:`read\_restart <read_restart>` commands.

If a fix ave/grid value is used, the current timestep must be a
multiple of the fix's *Nfreq*\ , so that its values are current, and
the fix must have produced output, e.g. in a run which ended on such a
timestep.

This command cannot be used with KOKKOS.

**Related commands:**

:doc:`fix adapt/macro <fix_adapt_macro>`, :doc:`adapt\_grid
<adapt_grid>`, :doc:`dump\_modify <dump_modify>`, :doc:`write\_grid
<write_grid>`

**Default:**

The keyword defaults are iterate = 1, minlevel = 1, maxlevel = 0,
thresh = more for rdecide and less for cdecide, combine = sum, no
noise, no region, and no file.


.. _sws: https://sparta.github.io
.. _sd: Manual.html
.. _sc: Section_commands.html
