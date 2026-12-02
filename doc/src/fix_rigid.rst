.. index:: fix rigid

fix rigid command
=================

**Syntax:**


.. code-block:: SPARTA

   fix ID rigid group-ID bodystyle dstyle args keyword value ...

* ID is documented in :doc:`fix <fix>` command
* rigid = style name of this fix command
* group-ID = ID of surface group containing surf elements which comprise the rigid bodies
* bodystyle = *single* or *type* or *custom*
  
  .. parsed-literal::
  
       single = all surfs in the group are one rigid body
       type = body ID of each surf = its surf type
       custom arg = name
         name = body ID of each surf = value of per-surf custom integer vector name

* dstyle = *body* or *infile* or *density*, followed by args
  
  .. parsed-literal::
  
       body args = several keyword/values pairs, all keywords must appear, in any order, only for a single body
         keyword = com and mass and moi and vcom and angmom
           mass value = mtotal
             mtotal = total mass of rigid body (mass units)
           com values = xcm ycm zcm
             xcm,ycm,zcm = center-of-mass (COM) of rigid body (distance units)
           moi values = ixx iyy izz ixy ixz iyz
             ixx,iyy,izz = 3 diagonal values of symmetric inertia tensor in space frame
             ixy,ixz,iyz = 3 off-diagonal values of symmetric tensor in space frame  (all 6 in mass-distance^2 units)
           vcom values = vxcm vycm vzcm
             vxcm,vycm,vzcm = COM velocity of rigid body (velocity units)
           angmom values = lx ly lz
             lx, ly, lz = angular momentum of rigid body in space frame (mass-distance^2/time units)

  
  .. parsed-literal::
  
       infile args = filename
         filename = name of file containing the attributes of every rigid body, one line per body

  
  .. parsed-literal::
  
       density args = rho
         rho = uniform mass density of the rigid bodies
               (mass/distance^3 units for 3d, mass/distance^2 for 2d)

* zero or more optional keyword/value pairs
  
  .. parsed-literal::
  
       keyword = vcom or angmom or remap or rotate or push or pushbound or pushstyle or pushdamp or force or outfile
          vcom values = vxcm vycm vzcm
            COM velocity of the rigid body, only with dstyle density
          angmom values = lx ly lz
            angular momentum of the rigid body, only with dstyle density
          remap value = cutcell or incremental
            method used to assign the moving body surfs to grid cells
          rotate value = euler or richardson
            scheme used to update the body orientation quaternion each step
          push values = k cutoff
            k = stiffness for push-off forces
                (force/distance units for pushstyle linear,
                 force/distance^3/2 units for pushstyle hertz)
            cutoff = apply push-off forces below this distance (distance units)
          pushbound value = yes or no
            yes to also apply push-off forces from non-periodic boundaries
          pushstyle value = linear or hertz
            force law used for push-off forces
          pushdamp value = gamma
            gamma = dashpot damping coefficient for push-off contacts
                    (force/velocity units, 0 = elastic)
          force values = fx fy fz
            fx,fy,fz = constant external force on the body COM (force units)
          outfile values = filename Nevery
            filename = write body state to this file every Nevery steps



**Examples:**


.. code-block:: SPARTA

   global rigid yes
   fix 1 rigid all single body mass 1.0 com 5 5 0 vcom 0 0 0 moi 2 2 3 0.5 0 0 angmom 0 0 0
   fix 1 rigid all single infile square.rigid outfile square.state 1000
   fix 1 rigid all single infile square.rigid push 1.0e-18 0.5 pushbound yes
   fix 1 rigid all single infile square.rigid force 0 -9.8e-22 0
   fix 1 rigid all single density 2700.0
   fix 1 rigid all single density 2700.0 vcom 60 0 0 angmom 0 0 6.8e-24
   fix 1 rigid all type infile circles.bodies push 1.0e-18 0.5
   fix 1 rigid all custom body density 2700.0

**Description:**

Define the properties of a group of surface elements which represent
a single rigid object, and time integrate its motion as a rigid body.
The object is embedded within a flow of particles and interacts with
the particles each timestep.  Particles which collide with the object
bounce off its moving surface and impart force and torque to it,
which cause the object to translate and rotate in response to the
flow.  The flow itself is affected by the presence and motion of the
object.  This can be useful for modeling the effect of gas flows on
large particulates.  See `Section 6.20 <Section_howto.html#howto_20>`_
for an overview of using rigid body objects in SPARTA.

Use of this fix requires the :doc:`global rigid <global>` command to be
set to *yes*, so that the particle move code checks for collisions
with moving surface elements.

Group-ID is the ID of the group of surface elements (lines in 2d or
triangles in 3d) which comprise the rigid bodies.  The *bodystyle*
setting assigns each surf in the group to a body.  With style
*single*, all the surfs in the group are one rigid body.  With style
*type*, the body ID of each surf is its surf type, as read by the
:doc:`read\_surf <read_surf>` command from a surf file with a type
column, or as offset by the *typeadd* keyword of that command.  With
style *custom*, the body ID of each surf is the value of the specified
per-surf custom integer vector, defined by the
:doc:`read\_surf <read_surf>` or :doc:`custom <custom>` commands.  Body IDs
must be integers from 1 to Nbody, and every body must have at least
one surf.  A surf in the group with body ID 0 is a static surf which
is not part of any body.  All the rigid bodies in a simulation are
defined by a single fix rigid command, so there can be as many bodies
as there are surf types.

The tools/rigid/replicate.py script creates a surf file with many
copies of a template body, each with its own surf type, plus a
matching file of per-body parameters for the *infile* style described
below; the examples/rigid/in.rigid.many input script runs 100 circles
made this way.

Each body must form a closed (watertight) object, which is checked
when the fix is defined: in 2d every point must be the first endpoint
of exactly as many body lines as it is the second endpoint, and in 3d
every edge must be traversed the same number of times in each
direction by the body triangles which share it.  The body must also
enclose a non-zero area (2d) or volume (3d): a zero-thickness body,
such as a single line or triangle traversed once in each direction,
passes the watertight test but has no interior for the cut-cell
routines to mark, and is rejected.  The surf normals must point
outward, away from the enclosed interior: the body is an object
surrounded by gas, not a container with gas inside it, and a body
traversed the wrong way round is rejected.

Bodies interact with each other via the push-off forces described
below: another body's surfs act as push-off sources just as static
surfs do, so with the *push* keyword enabled bodies are repelled by
each other before contact.  All push-off forces are computed once per
step after every body has moved to its end-of-step position, and each
body-body contact force is applied equal-and-opposite to both bodies
at the contact point, so body-body interactions conserve linear and
angular momentum exactly.

The force and torque on each body are tallied by this fix from every
collision of a particle with one of its surfs, on every timestep of a
run: the momentum the particle gives up, scaled by the ratio of real
to simulation particles and the timestep, is the force on the surf,
and the torque is taken about the center-of-mass of the body at its
mid-step position, exactly as a :doc:`compute surf <compute_surf>`
command with the *fx fy fz tx ty tz* values and its *com rigid*
setting tallies them.  Such a compute is not needed by the fix, but
can be defined to output the per-surf forces on the bodies.

The parameters of the rigid bodies can be specified in one of three
ways via the *dstyle* setting: *body*, *infile*, or *density*.  The
*body* style gives the parameters of a single body in the command
itself.  The *infile* style reads them from a file, one line per body.
The *density* style computes the mass, COM, and moments of inertia of
every body from its geometry.  Note that all these
parameters are specified in the coordinate frame of the simulation
box, also called the "space" frame.  See the discussion below of
"space" versus "body" frames for rigid bodies.

The *body* style allows the 5 parameters to be specified directly in
the input script.  The 5 are specified as arguments *com*, *mass*,
*moi*, *vcom*, *angmom*, each of which is followed by one or more
values.  The 5 arguments can be specified in any order.

The *mass* argument provides one value, the total mass of the rigid
body.

The *com* argument provides 3 values for the center-of-mass (COM)
coordinates of the rigid body.  For 2d systems, zcm must be zero.

The *moi* argument provides six values which are the moments of
inertia of the rigid body in its current configuration (as read from
a surface data file via the :doc:`read\_surf <read_surf>` command).
These are the matrix elements of the 3x3 symmetric inertia tensor of
the body in the space frame (not the body frame):


.. parsed-literal::

   Ixx = Sum_i m_i (y_i^2 + z_i^2)
   Iyy = Sum_i m_i (x_i^2 + z_i^2)
   Izz = Sum_i m_i (x_i^2 + y_i^2)
   Ixy = - Sum_i m_i x_i y_i
   Ixz = - Sum_i m_i x_i z_i
   Iyz = - Sum_i m_i y_i z_i

where the sum is over the mass distribution of the body and
(x_i,y_i,z_i) are coordinates relative to its COM.  For 2d systems,
the ixz and iyz components must be zero.

For simple shapes the values can be taken from analytic formulas,
e.g. a uniform disk of mass M and radius R in the xy plane has Izz =
1/2 M R^2 and Ixx = Iyy = 1/4 M R^2, a uniform cube of edge length A
has Ixx = Iyy = Izz = 1/6 M A^2 (in any orientation), with all
off-diagonal components zero.

For a shape with no analytic formula, the *density* style described
below computes the mass, COM, and all 6 moments of inertia from the
body geometry itself.

The *vcom* argument provides 3 values for the COM velocity of the
rigid body.  For 2d systems, vzcm must be zero.

The *angmom* argument provides 3 values for the angular momentum of
the rigid body in the space frame.  For 2d systems, lx and ly must be
zero.

The *infile* style allows the same 5 parameters to be read for every
body from a specified *filename*.  The format of the file is as
follows.  It can contain blank lines or comment lines starting with
"#" which are ignored.  Each other line lists a body ID followed by
the following 16 parameters in the order listed:


.. parsed-literal::

   ID mtotal xcm ycm zcm ixx iyy izz ixy ixz iyz vxcm vycm vzcm lx ly lz

Six more values may follow the 16, the force and torque on the body:


.. parsed-literal::

   ID mtotal ... lx ly lz fx fy fz tx ty tz

Every body must have a line, in any order, and all lines must list
the same number of values.
A file written by the *outfile* keyword always includes them.  They
matter only for run continuation, where they carry the force and
torque of the last completed step into the first step of the
continuation run; see the discussion of restarting below.

Note that these are the same 5 parameters, each with their respective
values, as those specified directly in the input script by the
*mass*, *com*, *moi*, *vcom*, and *angmom* keywords.  The meaning of
the parameters and values is the same for the *body* and *infile*
styles.
The *outfile* keyword described below writes a file in exactly this
format, which enables a simulation with a rigid body to be continued
in a subsequent run; see the discussion of restarting below.

The *density* style computes the mass, the COM, and all 6 moments of
inertia from the body geometry, for a body of uniform density *rho*.
It is the simplest choice for a shape which has no analytic formula,
such as a body read from an STL file or one of the meshes produced by
the tools described in :doc:`Section tools <Section_tools>`.  Only the
density is given:


.. code-block:: SPARTA

   fix 1 rigid body single density 2700.0

The volume integrals which define these quantities are converted into
sums over the body elements.  In 3d each triangle forms a tetrahedron
with the coordinate origin, signed by the triangle's winding, and the
volume, first moment, and second moments of those tetrahedra sum to
those of the body, since the parts outside the body cancel between
triangles.  In 2d the same reduction gives the standard closed forms
for the area, centroid, and second moments of a polygon.  Both are
evaluated in closed form, so the only error is round-off.  The
resulting inertia tensor is shifted from the origin to the COM.  For
2d the body is treated as a plate of unit thickness in z, consistent
with the rest of this command, so *rho* is a mass per unit area and
izz = ixx + iyy with ixz = iyz = 0 exactly.

The element sums are referenced to a point on the body rather than to
the coordinate origin.  Any reference point gives the same COM and the
same COM-relative inertia, but an origin-based sum would lose relative
precision like (R/L)^2 for a body of size L lying a distance R from the
origin, since its second moments are then of order V R^2 while the
answer is of order V L^2.  Referencing to the body holds the error at
round-off wherever the body sits in the box; the mass and COM are
well-conditioned either way.

Because the integration measures the surface elements themselves, the
values are those of the faceted body SPARTA actually simulates, which
for a coarse mesh differs slightly from the ideal shape the mesh
approximates.  A 1200-triangle sphere, for example, encloses about 1%
less volume than the sphere it represents, since a polyhedron
inscribed in a sphere is genuinely smaller.  This is usually what is
wanted: the mass and inertia then match the geometry the gas collides
with.  Note also that *read\_surf* transformations such as *scale*,
*trans*, and *rotate* are applied before this fix is defined, so the
computed values reflect the transformed geometry.

In an axisymmetric domain the integrals are instead over the volume of
revolution the profile generates; see the axisymmetric discussion
below.

The *density* style does not set the body's initial motion, which
cannot be derived from its shape.  Both default to zero and may be
given with the optional *vcom* and *angmom* keywords:


.. code-block:: SPARTA

   fix 1 rigid body single density 2700.0 vcom 60 0 0 angmom 0 0 6.8e-24

Those two keywords may only be used with the *density* style.  With
the *body* style, *vcom* and *angmom* are already two of its five
mandatory keywords, and with *infile* they are two of the 16 values in
the file.


----------


Internally, SPARTA converts some of these quantities to "body" frame
parameters, which are independent of the orientation of the body as
it rotates.  The inertia tensor is diagonalized to give 3 principal
moments of inertia and the principal axes of the body.  In the body
frame defined by the principal axes, the inertia tensor is diagonal
(just 3 values) and constant in time.  The orientation of the body
frame with respect to the space frame is stored as a quaternion and
updated as the body rotates.  The displacement of each line or
triangle corner point from the COM is stored in the body frame, and
the space-frame positions of all the points are regenerated from the
COM and quaternion each timestep, so that the body shape does not
drift over time.

Each timestep, the following operations are performed.  The
equations of motion of the body are time integrated with the velocity
Verlet scheme, as in the rigid-body fixes of LAMMPS.  At the start of
the step the COM velocity and angular momentum receive a half-step
kick from the force and torque accumulated during the previous step
(plus any constant external force from the *force* keyword), then the
COM position and quaternion are advanced by a full timestep using
these half-step velocities.  This gives the position and orientation
the body will have at the end of the timestep.  The second half-step
kick is applied at the end of the step, once the force and torque of
the current step are known (see below).

Before particles advect, each body surf is added to the collision
lists of every grid cell it sweeps through during the step, using the
union of its start-of-step and end-of-step positions.  This is called
swept collision coverage: because a fast body advances into cells that
did not contain it at the start of the step, a particle sitting in the
body's path would otherwise never be tested against the surf and would
be overtaken and deleted when the cell is later marked inside the body.
By covering the swept cells, every particle in the path is instead
tested against the moving surf and reflected off it.  A body moving
through stationary gas therefore deletes no particles; it pushes them
out of its way, imparting momentum to them.  A grid cell interior to
the body at the start of a step, part of which the body vacates during
the step, keeps its zero flow volume until the end-of-step re-cut:
gas-phase collisions are skipped in such a cell for that one step,
since its particles are in the thin sliver the body uncovered (or
inside the body, and about to be deleted).  (The swept coverage
augments the collision lists only; grid cell flow volumes and
INSIDE/OUTSIDE markings come from the *remap* keyword below and are
unaffected.)

Particle collisions with the moving surfs use the position of each
line or triangle as it translates and rotates during the step: a
particle can hit a surf which is moving toward or away from it,
including a surf which sweeps over a slowly-moving or stationary
particle.  The test is exact for a translating body.  For a rotating
body the particle path is mapped into the rotating frame, where it is
curved; the chord between its endpoints selects which element the
particle hits, and the time of the hit is then solved for on the
exact mapped path, so the hit time and point, the surface normal and
the wall velocity are all exact to round-off.  What remains
approximate is which element of the body is credited with the hit
when the crossing lies near the edge between two elements: the chord
meets the plane of an element at a slightly different place than the
curved path does, so a crossing close to a shared edge can be
attributed to the neighboring element, or fall just off the end of
both.  This is not a leakage path.  For a path which starts outside
the body, the chord is a single segment tested against every element
of the body, so a watertight body stays watertight in the mapped frame
and a particle cannot pass through the surface undetected; a missed
crossing of this kind is a grazing contact which leaves the particle
on the side it started, having transferred almost no momentum.

A path which starts *on* the body, i.e. the rest of the step of a
particle the body has just reflected, needs one more test.  Seen from
the rotating body, the Coriolis term bends a particle which leaves the
surface slowly back towards it, and one whose normal speed relative to
the wall is below about \|w\| times its speed times dt re-crosses the
surface within the step.  The chord from the hit point then runs
inside the body and crosses no element.  Such a path is recognized by
its mapped end lying behind the plane of the element it left, which a
departing particle can only reach by curving back; this happens for
about 1 in 10^4 reflections from a body spinning at 0.01 to 0.02
radian per step.  For those paths only, the elements of the body are
also tested on the exact curved path, and the particle collides again
with the element it re-enters through, which may be the one it left or
a neighbor.  Without this test such particles ended the step inside
the body and were deleted.  The effect scales with the rotation
angle per step, which is why a warning is issued when that angle
exceeds 0.1 radian (see below).

Each collision is performed in the local rest frame of the
moving wall: the wall velocity at the point of impact, vwall = vcom +
omega x r, is subtracted from the particle velocity, the assigned
surface collision model (:doc:`surf\_collide <surf_collide>`) is applied
using the surface normal at the time of the hit, and the wall velocity
is added back.  All surface collision models thus operate correctly on
the moving body.  The reflected velocity is then corrected for the
recoil of the finite-mass body, as described below.

At the end of the step, the force/torque tallies of all the
collisions with the body surfs are summed to become the force and
torque of the step (together with any push-off forces).  The
body position and orientation are updated to their end-of-step values,
the coordinates of all its lines or triangles are regenerated, and
the COM velocity and angular momentum receive the second half-step
kick from this force and torque, so that the velocities reported by
the fix are synchronized with its position and orientation.  Note
that during any one step the body moves with a single, already
determined velocity, which is what makes this explicit coupling
scheme well-defined; the impulse of a step is applied half at its end
and half at the start of the next.  For a smooth force the update is
second order accurate in the timestep, and for a constant force it is
exact: a body under a constant external force reproduces the analytic
trajectory to round-off at any timestep.

Gas forcing is not smooth, however, but a sequence of impulses, and
the accuracy differs between the two halves of the body state.  The
velocity is exact: the impulse a collision delivers does not depend on
where in the step it lands, so the COM velocity and angular momentum
after a collision reproduce the analytic two-body result to round-off,
independent of the timestep.  The position and orientation are first
order.  The body travels through the step at its pre-impulse velocity
and picks up the change at a step boundary rather than at the instant
of the hit, which displaces the trajectory by at most one step's worth
of body motion.  That offset vanishes linearly with the timestep.

The practical consequence is a phase error, not a conservation error:
momentum and angular momentum are carried exactly (see the invariants
above), and only the body's position within its trajectory lags.  It
is small when the body mass is large compared to the momentum imparted
by particles during a single step, which is the intended regime of this
command (large particulates).

A surface collision model reflects a particle as though the wall were
infinitely massive, so on its own it would return the particle's full
speed relative to the surface while the body also receives the full
impulse of the collision, counting the recoil energy of the body
twice and adding energy to the gas plus body system with every
collision, at a rate of order the mass of one simulation particle,
fnum times the species mass, over the body mass M.  This fix corrects
each collision for the recoil of the body: the impulse the collision
model produced is reduced by the response of the body at the hit
point, 1/M for translation plus the rotational term (r x n)^2 / I for
a hit at r from the center of mass, exactly as in an elastic collision
between the simulation particle and a free rigid body.  For a
frictionless model such as *specular* the impulse is along the
surface normal and the result is the exact two-body elastic
collision, which conserves energy.  For an accommodating model such as
*diffuse* the particle leaves relative to the recoiled surface
velocity.  The correction is applied to the particle velocity before
the surface tallies, so the impulse applied to the body is the
corrected one and momentum remains exactly conserved (see above);
angular momentum is conserved up to the motion of the COM within the
step, since the tallied torque is taken about the mid-step COM while
the recoil uses the COM at the time of the hit.  It is skipped for a collision in which a
surface reaction occurs.  It is exact down to a body as light as one
simulation particle; a lighter body would have to outrun the particle
within the step, which the coupling scheme cannot represent, so the
correction is inactive there and a warning is issued.  The one
remaining source of energy error is the coupling itself: during a
step the body moves at a single velocity while the impulses of all
its collisions accumulate, and since the drag of the gas correlates
those impulses with the body velocity, the energy exchanged is that
of a body whose velocity did not respond within the step.  The error
per step is of order the square of the fractional velocity change of
the body per step times its kinetic energy, i.e. first order in the
timestep, and negligible unless the body velocity changes by a large
fraction every step.  In a test with a body only 100 times heavier
than a simulation particle in a resting gas, whose velocity relaxes by
a third every step, the energy drift over 1000 steps fell from 3.3%
uncorrected to 0.5%, and the remainder halves with the timestep; for
a body 10000 times heavier it is a few parts in 10^6.  Because the body recoil takes effect only on the next step,
a particle leaving an accommodating surface relative to the recoiled
surface velocity could be overtaken by the surface during the rest of
the current step if its sampled outgoing speed is smaller than the
recoil; in that case, which has probability of order (m/M)^2 per
collision, the uncorrected reflection is kept.  In the extreme regime
of a body only about 100 times heavier than a simulation particle,
whose velocity then changes by a large fraction every step, such
slowly departing particles are occasionally deleted inside a rapidly
rotating body (see the deletion warning below); at a mass ratio of
1000 or more this does not occur.


----------


The *remap* keyword selects how the moving body surfs are re-assigned
to grid cells as the body moves, which is also discussed in `Section 6.20 <Section_howto.html#howto_20>`_.  In both modes the body surfs
participate in the standard cut and split cell machinery, so grid
cell flow volumes and INSIDE/OUTSIDE cell markings near the body are
those of the cut cells; the two modes differ in cost and in how the
markings of cells which the cut cannot decide on its own are
resolved, as described below.

The *remap incremental* mode (the default) re-cuts only the grid
cells near the body.  Each timestep a single pass collects the cells
overlapping the region each body moved through, and a cell is re-cut
only if the set of surfs overlapping it changed or if it is
overlapped by a body surf which moved.  Re-cutting a cell only
considers the static surfs already assigned to the cell plus the body
surfs, so the cost per step depends on the number of grid cells and
surfs near the bodies, not on the size of the grid or the total
number of surfs.  Cells the body interior moved over or away from are
re-marked as INSIDE or OUTSIDE.  All of this work is local to each
processor.

A cell whose flow volume the body breaks into disconnected pieces is
a split cell, which a body vertex lying just outside a cell face
produces routinely.  The *incremental* mode handles those too.  A
split cell which keeps its number of pieces is re-cut in place, with
no communication: each processor derives the same split of the same
cell from the replicated body geometry, including for the cells it
stores as ghosts.  A cell which gains or loses pieces needs its sub
cells created or removed, which changes the number of grid cells a
processor owns, so all such cells are collected and restructured
together at the end of the step, and the ghost cells are re-acquired
once.  Neither path re-maps the surfs or flood fills the grid.

If the change to a cell is structural in a way the incremental re-cut
cannot express - its surf count would exceed the :doc:`global surfmax <global>` setting, or its cut leaves the inside/outside
marking undecided - the fix falls back to the full grid re-map that
*cutcell* performs on every step, and issues a one-time warning
saying why.

For *remap cutcell*, at the end of every timestep, after the body
surfs move, all surfs are re-assigned to grid cells and cut/split
cell info including flow volumes and INSIDE/OUTSIDE cell markings is
re-computed, exactly as is done by the :doc:`fix move/surf <fix_move_surf>` command, including the flood fill
which marks the cells of the whole grid INSIDE or OUTSIDE.  This
performs a full grid re-map every timestep, which can be expensive
for large grids; it is chiefly useful as a reference for validating
*incremental*.  The *incremental* mode does not flood fill: a cell
whose cut leaves its markings undecided (all body surfs merely
touching its faces, as for a face lying exactly on a cell boundary)
falls back to a full re-map on that step, so both modes give the same
cell markings and volumes.  When an incremental re-cut changes the
marking of any cell, the emit fixes are notified to rebuild their
per-cell emission tasks, as a full re-map does.
Any particles found inside the body after the re-map are deleted, but
with swept collision coverage (see above) particles in the body's
path are reflected rather than overtaken, so in practice no particles
are deleted once a run is under way.

Particles which are inside the body when a run starts are deleted at
the start of the run.  The cumulative count of particles deleted
because they were inside a body is output as the scalar value of this
fix.  Because of swept collision coverage this count normally does not
grow after the start of a run, and a warning is issued at the end of a
run in which it did.  The usual cause is a body moving so far in one
step that it jumps entirely past a particle (see the motion-per-step
warnings below).  A body whose faces lie exactly on grid cell
boundaries, e.g. a box aligned with the grid, is handled correctly:
the moving-surf collision test uses the same particle path, clipped
to the faces of the cell, as the test for a static surf, so a body
face which coincides with a cell face cannot be tunneled through.


----------


The *rotate* keyword selects the scheme used to advance the body
orientation quaternion each step.  The default *euler* update holds
the angular velocity fixed over the step and applies the exact
rotation by angle \|w\|\*dt about w, which is precisely the motion the
moving-surf collision tests assume during the step, so the geometry
installed at the end of the step is the one particles were reflected
from.  The *richardson* option uses the Richardson iteration employed
by LAMMPS rigid-body fixes: it re-evaluates the angular velocity at
the half step from the angular momentum (constant over the step) and
combines full- and half-step quaternion updates, which better
follows the precession of an asymmetric body.  Both schemes conserve
angular momentum exactly; they differ only in the orientation
accuracy.  The *euler* update is first order in the timestep and
*richardson* is second order: on a freely tumbling asymmetric body
richardson reproduced the analytic polhode period to 5e-8 relative,
against 7e-3 for euler at the same timestep.  Prefer *richardson* when
the body orientation itself matters, noting that its rotation is then
no longer exactly the constant-rate rotation the collision tests
assume, a difference of the same order as the rest of the gas-body
coupling.

The *push* keyword enables push-off forces which repel the body from
static (non-body) surface elements, and from other rigid bodies,
before it touches them.  If any corner point of a body line or
triangle comes within *cutoff* distance of a source surf element, a
repulsive force is applied to the body at that point, directed away
from the element (see below).  When the source element
belongs to another rigid body, the reaction force is applied
equal-and-opposite to that body at the same contact point, so
body-body contacts conserve linear and angular momentum exactly;
reaction forces are applied even to bodies which do not use the
*push* keyword themselves.  Static surf elements are binned once per
run, so the per-step cost scales with the number of nearby elements,
not the total number of static surfs.  With overlap delta =
cutoff - d, where d is the distance from the point to the element,
the force is


.. parsed-literal::

   F = k delta            for pushstyle linear (the default)
   F = k delta^(3/2)      for pushstyle hertz

The *linear* law is a simple spring with bounded stiffness; its
maximum force is k\*cutoff.  The *hertz* law is the Hertzian contact
force for elastic contact of curved bodies, the standard model for
particulate contact mechanics: both the force and its derivative
vanish smoothly at the cutoff.  For either law the contact must be
resolved by the timestep: stiffer k means shorter contacts, and an
under-resolved contact does not conserve energy.  The force
contributes both force and torque to the body.  Each (corner point,
static element) pair within the cutoff contributes its own force, so
k is a per-contact stiffness.  Two bodies which both use the *push*
keyword engage the corner points of each against the elements of the
other, so a body-body contact has about twice as many contacts, and
twice the effective stiffness, as the same body meeting a static surf
or a body without *push* (which only receives reaction forces).  The
force acts along the direction from the closest point of the source
element to the corner point, which is the outward normal of the
element when the closest feature is its interior; when the closest
feature is an edge or a vertex, as it is for most contacts with a
faceted curved surface, this direction is what keeps each contact
force the gradient of its spring potential, so that the contacts
conserve energy.  Every element within the cutoff contributes, on
either side of it, so the total contact force is the gradient of the
sum of the per-element spring potentials: the only energy error of a
contact resolved by the timestep is then the second-order error of
the time integration itself, which falls by a factor of four each
time the timestep is halved and has no secular drift.  A corner point
inside a wall thinner than twice the cutoff is repelled by both of its
faces
at once, whose potentials add to a barrier peaking at the near
surface, so a thin wall repels a body rather than propelling it
through.

The push-off spring has a finite range, so it can only absorb a finite
amount of kinetic energy: for a linear spring the work done in
compressing N contacts through the full cutoff is N k cutoff^2 / 2.  A
body which arrives with more kinetic energy than that is not stopped;
it passes through the source surface and out the other side, with no
warning from the push-off model itself; if it then overlaps a static
surface, the grid cut of the cells holding both fails with an error.
When sizing k, check that


.. parsed-literal::

   N k cutoff^2 / 2 >> 1/2 M v^2

for the fastest approach speed v the body will reach, where N is the
number of contacts which engage.  N counts (corner point, source
element) pairs, so it is larger than the number of corner points: a
2d square meeting a flat wall face-on engages four contacts, since
each of the two leading corners belongs to two body lines.

The *pushdamp* keyword adds a dashpot term to each contact, forming
the standard DEM spring-dashpot contact model:


.. parsed-literal::

   F = k delta^n + gamma d(delta)/dt

where d(delta)/dt is the approach rate of the body corner point
relative to the source surface, along the same contact direction as
the spring force, including the motion of another
rigid body when the source is one.  The dashpot removes energy during
a collision, producing an inelastic bounce with a coefficient of
restitution controlled by gamma; the total contact force is clamped
at zero, so the dashpot never produces adhesion as a contact ends.
With gamma = 0 (the default) contacts are elastic.
The *pushbound* keyword additionally applies the same spring force
from the (non-periodic) boundaries of the simulation box, to keep the
body inside the box; a corner point which has crossed a boundary is
pushed back with the maximum force k\*cutoff.  Push-off forces are
computed for the
end-of-step geometry and are included in the force and torque of the
step.  The total push-off force is
included in the global vector output of this fix (see below).

The *force* keyword applies a constant external force to the COM of
the body every timestep, in addition to the forces from particle
collisions and push-off contacts.  For example, a body of mass M in a
gravitational field g pointing in -y would use *force* 0 -M\*g 0.  For
2d systems, fz must be zero.

The *outfile* keyword writes the current state of every rigid body
(one line per body in the *infile* format, with the moments of
inertia given in the space frame for the current body orientation) to
the specified file every Nevery timesteps.  The file is overwritten
each time, so it always contains the most recent state.


----------


**Restart continuation:**

No information about this fix is written to :doc:`binary restart files <restart>`.  To continue a simulation with a rigid body, use
the *outfile* keyword to periodically write the body state to a file,
and start the continuation run with the *infile* style pointing at
that file.  The restart file itself stores the current (moved)
coordinates of all surface elements, which this fix combines with the
infile parameters to re-initialize the body-frame representation.

The outfile stores the force and torque on the body as well as its
position and velocity.  This is what makes the continuation exact: the
body is moved on each step by the force and torque accumulated on the
previous one, so a continuation which began with zero force would lose
one step's impulse.  The error is invisible for a body in free flight,
but not for one which is in contact with a surface, or in a dense
flow, when the state is written.

A :doc:`read\_restart <read_restart>` file stores the surface elements
but not the assignment of surface collision models to them, so the
:doc:`surf\_collide <surf_collide>` and :doc:`surf\_modify <surf_modify>`
commands must be re-issued in the continuation script, as they must
for any run which restarts a simulation with surfaces.

Two caveats.  The cumulative count of deleted particles output as the
scalar of this fix restarts at zero, since it is a diagnostic rather
than part of the body state.  And for a body whose principal moments
of inertia are degenerate (e.g. a square, where ixx = iyy), the
diagonalization of the inertia tensor may pick different principal
axes than the original run did, so the quaternion output of the
continuation run need not match.  The body motion is unaffected: the
shape is re-derived from the moved coordinates in whichever body frame
is chosen.


----------


**Restart, output info:**

This fix computes a global scalar, a global vector, and a global
array, which can be accessed by various output commands at any
timestep.  The scalar is the cumulative number of particles deleted
because they ended up inside a moving body.  The array has one row
per body, in body ID order, and 22 columns.  The vector is only
defined when there is a single body, and has the same 22 values:

* 1,2,3 = xyz coords of the center of mass (COM) (distance units)
  4,5,6 = xyz components of the COM velocity (velocity units)
  7,8,9 = xyz components of the force acting on the COM (force units)
  10,11,12 = xyz components of the torque acting on the body (force-distance units)
  13,14,15 = xyz components of the angular velocity of the body (1/time units)
  16,17,18,19 = quaternion for the orientation of the body
  20,21,22 = xyz components of the push-off force acting on the COM (force units)

All vector quantities are in the space frame for the current
orientation of the rigid body.  The force and torque are those
accumulated on the most recent timestep, half of which has been
applied to the body at the end of that step and half of which will be
applied at the start of the next; they include the push-off forces,
which are also reported separately in values 20-22, but not the
constant external force of the *force* keyword, which is applied
separately and is not part of the tallied force.

The velocities in values 4-6 and 13-15 are synchronized with the
position and orientation in values 1-3 and 16-19, all at the end of
the timestep just completed; the rate at which the body was rotated
over that step was the half-step angular velocity, which differs by
half a step's torque.  The angular momentum, which is exact and
constant in the absence of torque, can be written with the *outfile*
keyword.

This fix performs several validity checks when it is defined and
initialized: the body must be watertight and enclose a non-zero area
or volume (see above), its mass must
be positive, its principal moments of inertia must be positive and
satisfy the triangle inequality I1 + I2 >= I3 in 3d, or its moment
about the z axis must be positive in 2d, and the surf collision model
of the body surfs must not itself impose a wall motion (the *translate* and
*rotate* options of :doc:`surf\_collide <surf_collide>` diffuse, and the
piston style), since the motion of the body is what the surfs
follow.  During a run, a
one-time warning is issued if the body rotates by more than 0.1
radian in a single timestep (which degrades the accuracy of
moving-surf collisions), if any body surf point moves farther than
the smallest grid cell in a single timestep (which degrades the
accuracy of the re-assignment of surfs to grid cells), or
if the body exits the simulation box entirely (after which it no
longer interacts with any particles).

A body whose position, velocity, or rotation stops being a finite
number is a hard error.  The pose computed each step is handed to the
body surf coordinates, to the moving-surf collision tests, and to the
cut/split geometry which recomputes cell volumes, and none of those can
do anything sensible with an Inf or a NaN, so the run stops where the
value is produced rather than where it is used.  The usual cause is a
body mass at or below the mass a single computational particle carries,
which is *fnum* times the species mass: one gas collision then changes
the body velocity by more than the collision speed and the body
accelerates without bound.  Choose the body mass, or in *density* style
the density, so that the body is much heavier than one computational
particle.  A *push* stiffness large enough that the contact period is
shorter than the timestep does the same thing.


----------


**Axisymmetric domains:**

In an axisymmetric domain a line surf element in the (x,r) half plane
stands for the surface of revolution it sweeps about the x axis, so a
rigid body built from such elements is a body of revolution.  The only
motions which keep it one are translation along the axis and spin about
the axis: a body of revolution is unchanged by a rotation about its own
axis, but any transverse motion would carry it off the axis and it
would no longer be a body of revolution.  A rigid body in an
axisymmetric domain therefore has two degrees of freedom rather than
six, and SPARTA rejects a *com*, *vcom*, *angmom*, *force*, or *moi*
setting with a non-zero transverse component.  Of the moments of
inertia only ixx is ever used, since the body can only spin about its
own axis; iyy and izz are carried and reported but do not affect the
motion.

Dropping the transverse force and torque is not a constraint imposed on
the physics; it is the azimuthal average of it.  A simulated particle
in an axisymmetric run stands for real molecules at every azimuth
around the ring at its radius, so the force it exerts is averaged
around that ring before the body responds.  A radial force applied at
azimuth phi points along (cos phi, sin phi) in the space frame and an
azimuthal one along (-sin phi, cos phi); both average to zero.  What
survives is the axial force and the torque about the axis, which
:doc:`compute surf <compute_surf>` tallies as tx = r fz with the hit
point at (x,r,0) and the COM on the axis.  The same average is applied
to the body's response to a single collision, which is what makes the
recoil correction correct here: an impulse along the axis moves the
body with 1/M, an impulse in the azimuthal direction spins it with
r^2/ixx, and a radial impulse moves it not at all.

The body's mass and moments of inertia are those of the whole
three-dimensional body of revolution, not values per radian.  The
*density* style computes them from the volume of revolution the profile
generates, by the same divergence-theorem reduction used in 2d and 3d;
for a profile made of straight segments every integral is again an
exact polynomial in the end points, so a cylinder or a cone is
represented exactly.  Only ixx enters the dynamics, since the body can
only spin about its own axis, but the transverse moments are computed
and reported as well.

The body profile may terminate on the axis.  The surface of revolution
is closed there whether or not the profile closes in the plane: a
semicircle from (-R,0) to (R,0) generates a sphere, whose poles are not
holes.  A free end anywhere else is still a hole and is rejected.  The
profile must be traversed so that its element normals point out of the
body, which for a body of revolution means running in the +x direction
over the outer surface; this is the same convention as in 2d and 3d,
but note that it gives a positive volume of revolution where the planar
2d convention gives a negative signed area.  An element lying flat on
the axis is rejected: it sweeps out no area.

Because a spin about the axis maps the surface onto itself, the body
geometry only translates, and the collision test for a moving body
reduces to a Galilean boost along the axis.  That makes the moving-surf
intersection exact for a body of revolution, with none of the chord
approximation the 2d and 3d rotating-body tests use, at any spin rate
and any translation speed within a timestep.  The consequence for the
reported body state is that the quaternion is held at the identity and
the spin appears only in omega_x; the warning about rotation per
timestep does not apply and is not issued.

The axis is not a wall.  If the *push* keyword is used, contacts with
the ylo boundary are not computed, since a body of revolution is
expected to reach r = 0.  Contacts elsewhere are weighted by the
circumference 2 pi r of the ring the contact point stands for, so with
an axisymmetric domain *kpush* is a force per unit length of contact
rather than a force.  A contact force lies in the (x,r) plane, so it
never spins the body.

**Restrictions:**

The :doc:`global rigid <global>` command must be used to enable
moving-surf collisions in the particle mover.  Only one fix rigid
command can be defined; it defines all the rigid bodies.  The *body*
style can only be used when there is a single body.

Rigid bodies can be used with explicit surface elements, both
non-distributed and distributed (:doc:`global surfs <global>`
explicit/distributed); implicit surfs are not supported.  With
distributed surfs each processor stores the static surfs which
overlap its own and ghost grid cells, plus a copy of the surfs of the
bodies which can reach those cells, added as a body approaches; a
body far from a processor's sub-domain costs it no surf storage.
The body geometry itself (corner points and per-body state) is
replicated on every processor.  So the total surf collection, and the
total number of bodies, can be much larger than any one processor's
share of them.  Both *remap* modes work with distributed surfs.  Body
surf elements cannot be transparent.

Body surf elements may carry a :doc:`surf\_react <surf_react>` model
only if every reaction in it leaves exactly one particle, which for
:doc:`surf\_react prob <surf_react>` means a file of *exchange* reactions
alone.  Such a reaction may change the species, and hence the mass, of
the particle; the collision impulse is then the difference of two
different momenta and the recoil correction described below uses the
post-collision mass.  A reaction which destroys the particle, produces
a second one, or adsorbs it onto the surface is rejected: the body's
recoil is not defined when one incoming particle does not map to one
outgoing particle, and such a reaction would also move mass between
the gas and the body, whose mass this fix holds fixed.  Because the grid may be re-mapped
on any step, with distributed surfs a :doc:`surf\_react adsorb <surf_react_adsorb>` model in its *surf* mode on any surfs
requires its *nsync* setting to be 1.  A :doc:`fix emit/surf <fix_emit_surf>` command cannot emit from the body
surfs, since its emission tasks are built from the surf positions at
the start of a run.  The *incremental*
remap mode assumes the body does not pass through the interior of
closed static geometry, whose interior cells it would type by the
body alone.

Surfs cannot be removed or re-numbered, nor the body surfs moved by
another command, nor the body's surf group changed, after a fix rigid
command is defined; surfs may be appended (they become static surfs).  With distributed surfs the collision model, reaction
model, transparency and group membership of the body surfs cannot be
changed after the fix is defined either, since the fix builds its
local copies of body surfs from a replicated table of these
attributes; issue the :doc:`surf\_modify <surf_modify>`
commands for the body surfs before the fix rigid command, and an
error is generated at the start of a run if they have changed.  With
non-distributed surfs such changes are picked up at the start of the
next run.

Per-surf tallies of :doc:`compute surf <compute_surf>` other than the
force and torque, such as pressure and shear stress, resolve
quantities along the surf normal stored at the start of the step, not
the normal at the time of the hit, so on a rotating body they are
approximate to the rotation per step.  A :doc:`global field <global>` or
per-particle field perturbs the particle paths within a step while the
moving-surf collision test assumes straight paths, so the hit time on
a body is approximate to the same order as the field perturbation.

The body must be a closed (watertight) object which encloses a
non-zero area or volume, with its surf normals pointing outward.  The
body must stay
within the simulation box if the boundaries it would cross are
periodic; body coordinates are not wrapped across periodic
boundaries, so an error is generated in that case.  The body may exit
the domain through non-periodic boundaries.  Particles are not
prevented from being emitted inside the body region during a run
(e.g. by :doc:`fix emit/face <fix_emit_face>` with an emission region
overlapping the body).

This fix must be defined before any :doc:`fix balance <fix_balance>`,
:doc:`fix adapt <fix_adapt>`, or :doc:`fix move/surf <fix_move_surf>`
command, so that it re-cuts the grid cells for the moved body before
the grid is re-balanced, adapted, or re-mapped to moved static surfs.

If this fix is deleted via the :doc:`unfix <unfix>` command, the
:doc:`global rigid <global>` setting should also be set to *no*.  The
body then remains as a static object at its current position which
particles continue to collide with.


----------


The *rigid/kk* style is part of the KOKKOS package and is selected
automatically by the `-sf kk <Section_start.html#start_7>`_ command-line
switch; when the KOKKOS package is active (the "-k on" switch) the
*rigid/kk* style must be used, and the plain style generates an
error.  The KOKKOS version performs the moving-surf collision tests
and the force/torque tallies in the KOKKOS particle mover, on the GPU
or host threads, and runs the rest of the per-step work sized by the
particles, the grid cells or the body surfs there as well: the
per-body force sums, the body geometry and bounding boxes from the
new pose, the collision lists of the cells the bodies sweep through,
the search for the cells the re-cut must visit, their new surf lists,
the cut of the cells whose list changed (in 2d and 3d, by device
versions of the cut routines) and their re-typing, the deletion of
particles inside the bodies and the re-assignment of particles to sub
cells.  The body time integration, the push-off contacts and the
restructuring of split cells run on the host, and the device copy of
the grid is patched with those changes rather than re-copied.  Each
timestep the poses of the bodies and the results of the changed cells
cross to the device, and nothing sized by the particles, the body
surfs or all grid cells.  The host copies of the body surfs are
refreshed on output steps and whenever the grid is rebuilt, so dumps,
restart files and other host readers see the current geometry.  The
results are
statistically equivalent to those of the non-KOKKOS version, since
the KOKKOS surface collision models use a different random number
stream; with the SPARTA_KOKKOS_EXACT build option and the Serial
backend they are identical.

**Related commands:**

:doc:`global rigid <global>`, :doc:`compute surf <compute_surf>`,
:doc:`fix move/surf <fix_move_surf>`, :doc:`read\_surf <read_surf>`

**Default:**

The option defaults are remap = incremental, rotate = euler,
pushbound = no, pushstyle = linear, pushdamp = 0.0, force = 0 0 0,
no push-off forces, no outfile.  For dstyle = density, vcom = 0 0 0
and angmom = 0 0 0.


----------


A regression test suite for rigid bodies, with analytic checks of
ballistic motion under external force, push-off bounces, gas+body
momentum conservation, overrun robustness, remap-mode consistency
with and without large static geometry and split cells, symmetric
and asymmetric two-body collisions, and distributed-surf runs, is
available in the tools/testing/rigid directory.
