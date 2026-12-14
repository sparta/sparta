.. index:: fix field/forcing/grid

fix field/forcing/grid command
==============================

fix field/forcing/grid/kk command
=================================

**Syntax:**


.. parsed-literal::

   fix ID field/forcing/grid epsilon tau Nk kx1 ky1 kz1 kx2 ky2 kz2 ...

* ID is documented in :doc:`fix <fix>` command
* field/forcing/grid = style name of this fix command
* epsilon = forcing intensity (acceleration\^2 \* time units, see below)
* tau = correlation time of the forcing (time units)
* ``Nk`` = number of forced wave vectors
* ``kx1 ky1 kz1 ...`` = ``Nk`` wave vectors, each given as 3 integer mode numbers

**Examples:**


.. parsed-literal::

   fix force field/forcing/grid 5.0e7 1.0e-6 4 1 0 0  0 1 0  0 0 1  1 1 0
   global field grid force 10

   fix force field/forcing/grid 5.0e7 1.0e-6 3 1 0 0  0 1 0  1 1 0     # 2d

**Description:**

Apply a random, time-correlated, divergence-free (solenoidal)
acceleration field to the gas in a periodic simulation box.  This is a
stochastic forcing commonly used to drive and sustain turbulence, or
other fluctuating flows, with energy put into a few chosen low wave
number Fourier modes of the velocity field.

The ID of this fix is used by the :doc:`global field grid <global>`
command, which applies the field to particles when they are advected
during a simulation run.  The field is evaluated at the center point of
each grid cell and acts on all particles in the cell, in the same way
as for the :doc:`fix field/grid <fix_field_grid>` command.  Each
timestep when a particle is advected the acceleration vector (a) for
the grid cell it is in acts as a perturbation on straight-line motion
which affects both the end-of-timestep position (x) and velocity (v)
vectors of the particle:


.. parsed-literal::

   xnew = x + dt\*v + 0.5\*a\*dt\^2
   vnew = v + dt\*a

The acceleration field is a sum of Fourier modes, one for each of the
``Nk`` specified wave vectors:


.. parsed-literal::

   a(x,t) = sum_k 2 Re[ F_k(t) exp(i k.x) ]

where the sum is over the wave vectors *k* and F_k is a complex vector
of Fourier coefficients for mode *k*.  Each wave vector is specified as
3 integer mode numbers :math:`(n_x,n_y,n_z)` and corresponds to the
physical wave vector :math:`k = 2\pi (n_x/L_x, n_y/L_y, n_z/L_z)`,
where :math:`L_x,L_y,L_z` are the box lengths.  Using integer mode
numbers ensures the field is periodic across the simulation box.  A
mode :math:`(n_x,n_y,n_z)` and its negative :math:`(-n_x,-n_y,-n_z)`
describe the same mode, so only one of the two should be listed.

Each Cartesian component of the real and imaginary part of the
coefficients f_k, before the projection described below, is an
independent Ornstein-Uhlenbeck (OU) random process with correlation
time *tau*.  When the field is updated,
the coefficients are advanced over the elapsed time interval dt since
the last update by


.. parsed-literal::

   f_k(t+dt) = (1 - dt/tau) f_k(t) + sqrt(2 epsilon dt)/tau \* N(0,1)

where N(0,1) is a Gaussian random number with zero mean and unit
variance.  F_k is then the projection of f_k onto the plane normal to
the wave vector *k*,


.. parsed-literal::

   F_k = f_k - k (k.f_k)/(k.k)

which makes the field divergence free.  All coefficients start at zero
when the fix is defined, so the forcing builds up over a time of order
*tau*.  Once it has, each component of the real and imaginary part of
f_k has a variance of approximately epsilon/tau.  For a fixed *tau*,
*epsilon* thus sets the strength of the forcing; the rate of energy
input into the gas is proportional to *epsilon*.

The coefficients are advanced, and the field re-evaluated for every
grid cell, once every *Nfreq* timesteps, as specified by the
:doc:`global field grid <global>` command.  The field is constant in
between.  *Nfreq* must be > 0, since the field is time dependent.  The
explicit OU update above is accurate when the update interval
*Nfreq*\*dt is small compared to *tau*.  It is unstable for an interval
of 2\*\ *tau* or more, which is an error.  A warning is printed if the
interval is larger than *tau*.  The elapsed time dt is the simulation
time that passed while running, so it remains correct if the timestep
size is changed during a run by the :doc:`fix dt/reset <fix_dt_reset>`
command or between runs by the :doc:`timestep <timestep>` command.
Resetting the timestep number between runs with the
:doc:`reset_timestep <reset_timestep>` command does not advance the
forcing.

For 2d simulations, the z mode number of every wave vector must be 0,
and only the x and y components of the field are applied to particles.

The random numbers used to advance the coefficients are generated
identically on every processor, from a seed drawn from the random number
generator set by the :doc:`seed <seed>` command.  The field is thus a
deterministic function of the cell center point, and it does not depend
on the number of processors or on how grid cells are assigned to them.
When grid cells move between processors, due to load balancing or grid
adaptation, the field is re-evaluated for the new set of owned grid
cells from the current coefficients.  This does not advance the
coefficients.

Note that the :doc:`global field <global>` command provides three
alternatives for specifying an external field:


.. code-block:: SPARTA

   global field constant ...     # field is constant in space and time
   global field particle ...     # field is applied on a per particle basis
   global field grid ...         # field is applied on a per grid cell basis

This fix is only used for per-grid fields.

Note that the field values are in units of acceleration
(distance/time\^2, see the :doc:`units <units>` command), not force.
Accordingly *tau* is in time units and *epsilon* in units of
acceleration\^2 \* time.  The field acts on all particle species
equally, irrespective of their mass.


----------


**Restart, output info:**

This fix writes the state of its Fourier coefficients, and the
simulation time at which they were last updated, to :doc:`binary
restart files <restart>`.  To continue the forcing from that state, the
fix must be defined again in the input script after the restart file is
read with the :doc:`read_restart <read_restart>` command, using the
same fix ID and the same wave vectors.  The values of *epsilon* and
*tau* can be changed.  The state of the random number generator is not
stored, so the continued run is statistically, but not exactly,
equivalent to an uninterrupted run.  See the :doc:`read_restart
<read_restart>` command for more info.

This fix stores a per-grid cell array of values which can be accessed
by various output commands on any timestep, e.g. by the :doc:`dump grid
<dump>` command.  The values are the x,y,z components of the
acceleration at the center point of each grid cell.  The number of rows
in the array is the number of grid cells this processor owns.  The
array always has 3 columns.  For 2d simulations the third (z) column is
zero.  For a newly defined fix, the values are zero until the field is
first updated during the first run.  For a fix whose state was restored
from a restart file, the field is evaluated from the restored
coefficients at the start of the first run.


----------


Styles with a *kk* suffix are functionally the same as the
corresponding style without the suffix.  They have been optimized to
run faster, depending on your available hardware, as discussed in the
:doc:`Accelerating SPARTA <Section_accelerate>` section of the manual.
The accelerated styles take the same arguments and should produce the
same results, except for different random number, round-off and
precision issues.

For this fix, the Fourier coefficients are advanced on the host, using
the same random numbers as the non-accelerated style, and the field is
evaluated for all grid cells on the device.

These accelerated styles are part of the KOKKOS package. They are only
enabled if SPARTA was built with that package.  See the `Making SPARTA
<Section_start.html#start_3>`_ section for more info.

You can specify the accelerated styles explicitly in your input script
by including their suffix, or you can use the `-suffix command-line
switch <Section_start.html#start_7>`_ when you invoke SPARTA, or you can
use the :doc:`suffix <suffix>` command in your input script.

See the :doc:`Accelerating SPARTA <Section_accelerate>` section of the
manual for more instructions on how to use the accelerated styles
effectively.


----------


**Restrictions:**

The simulation box must be periodic in all dimensions.  This fix cannot
be used for axisymmetric simulations.

The fix must be used with the :doc:`global field grid <global>`
command with *Nfreq* > 0 for the field to be updated and applied.

**Related commands:**

:doc:`fix field/grid <fix_field_grid>`, :doc:`fix field/particle
<fix_field_particle>`, :doc:`global field <global>`

**Default:** none


.. _sws: https://sparta.github.io
.. _sd: Manual.html
.. _sc: Section_commands.html
