.. index:: fix adapt/macro

fix adapt/macro command
=======================

**Syntax:**


.. code-block:: SPARTA

   fix ID adapt/macro Nfreq args ...

* ID is documented in :doc:`fix <fix>` command
* adapt/macro = style name of this fix command
* Nfreq = perform macro grid adaptation every this many steps
* args = all remaining args are identical to those defined for the :doc:`adapt\_macro <adapt_macro>` command

**Examples:**


.. code-block:: SPARTA

   fix 1 adapt/macro 1000 all coarsen refine variation f_ave[2] 0.05 0.0
   fix 1 adapt/macro 1000 all coarsen refine variation f_ave[2] 0.05 0.0 noise f_ave[1] 2.0 iterate 4 file macro.*.grid

**Description:**

This command performs on-the-fly adaptation of the macro grid as a
simulation runs, by refinement or coarsening or both.  Macro grid
adaptation can also be performed before or between simulations by
using the :doc:`adapt\_macro <adapt_macro>` command, which describes
the macro grid and the arguments of this command.

Adaptation is performed every *Nfreq* timesteps.  When this fix is
deleted by the :doc:`unfix <unfix>` command, the macro grid is frozen:
it keeps its current cells for the rest of the simulation, and they
are still used for output, e.g. by the *macro* keyword of the
:doc:`dump\_modify <dump_modify>` command.

Unlike for the :doc:`fix adapt <fix_adapt>` command, the *iterate*
keyword can be used with fix values.  This is because the values of
candidate macro cells are re-evaluated from the summed tallies of their
grid cells, which do not change between iterations.  With *iterate* 1,
the macro grid is coarsened by at most one level each time the fix is
invoked.

If a :doc:`fix ave/grid <fix_ave_grid>` value is used, *Nfreq* must
be a multiple of the *Nfreq* of the fix ave/grid command, so that its
values are current when the macro grid is adapted.  Each fix ave/grid
command whose values are used must also be defined before this fix.
If a fix ave/grid command has not produced output yet when this fix
is invoked, e.g. because it was defined on a timestep which is not a
multiple of its *Nfreq*\ , the macro grid is not adapted on that
timestep and a warning is printed.

If the grid is adapted by a :doc:`fix adapt <fix_adapt>` command on
the same timestep as the macro grid, it is best to define this fix
before the fix adapt command, so that the macro grid is adapted first.
Grid cells created by fix adapt have no fix ave/grid values until the
next output of fix ave/grid, and macro cells which contain them are
not adapted until then, see the :doc:`adapt\_macro <adapt_macro>`
command.  The macro grid is kept when the grid is adapted, and it
exists from the time this fix is defined, so grid cells refined by fix
adapt stay in their macro cell also before the first adaptation of the
macro grid.

Another typical use is to first adapt the grid until it resolves the
flow, then delete the fix adapt command and adapt the macro grid on
the final grid.

The values used to adapt the macro grid have statistical noise.  If a
fix ave/grid command averages with its *ave one* setting, each
adaptation sees an independent average with the same noise.  Macro
cells whose variation is close to a tolerance of the *variation* style,
e.g. in a weak gradient, are then merged and split again from one
adaptation to the next, and the macro grid keeps changing even if the
flow is steady.  For a steady flow, use the *ave running* setting once
the flow has developed.  The noise of the running averages decreases
with time, as does the noise tolerance of the *noise* keyword, which
uses the number of samples in the average, so that fewer macro cells
change at each adaptation and the macro grid converges.

If the *file* keyword is used, the filename must include a "\*"
character, which is replaced by the current timestep, so that a new
file is written each time the macro grid changes.

----------

**Restart, output info:**

No information about this fix is written to :doc:`binary restart
files <restart>`.  The macro grid itself is stored in restart files,
see the :doc:`adapt\_macro <adapt_macro>` command.

This fix computes a global scalar which is a flag for whether any
macro cells were changed on the last timestep it was invoked.  The
value of the flag is 1 if any macro cells were refined or coarsened,
else it is 0.

This fix also computes a global vector of length 3.  The first value
is the number of macro cells which were refined, the second is the
number which were coarsened, both on the last timestep the fix was
invoked.  The third value is the number of cells in the macro grid
after that adaptation.  If a :doc:`fix adapt <fix_adapt>` command
defined after this fix adapts the grid on the same timestep, the cells
it adds to the macro grid, e.g. children of a refined cell with
surfaces, which are their own macro cells, are counted only at the
next invocation of this fix.

**Restrictions:**

This fix cannot be used with KOKKOS.

**Related commands:**

:doc:`adapt\_macro <adapt_macro>`, :doc:`fix adapt <fix_adapt>`,
:doc:`dump\_modify <dump_modify>`, :doc:`write\_grid <write_grid>`

**Default:** none


.. _sws: https://sparta.github.io
.. _sd: Manual.html
.. _sc: Section_commands.html
