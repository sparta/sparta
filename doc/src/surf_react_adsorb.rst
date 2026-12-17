.. index:: surf\_react adsorb

surf\_react adsorb command
==========================

surf\_react adsorb/kk command
=============================

**Syntax:**


.. code-block:: SPARTA

   surf_react ID adsorb model infile(s) Nsync type temp n_sites adsp1 adsp2 ...

* ID = user-assigned name for the surface reaction model
* style = *adsorb* or *adsorb/kk*
* model = *gs* or *ps* or *gs/ps*
  
  .. parsed-literal::
  
       gs = gas-surface reactions
       ps = pure-surface reactions
       gs/ps = both gas-surface and pure-surface reactions

* infile(s) = file(s) with list of surface chemistry reactions
  
  .. parsed-literal::
  
       one file for model gs or ps
       two files for model gs/ps, gs file first, ps file second

* Nsync = perform PS reactions and sync across processors every this many timesteps
* type = *face* or *surf*
  
  .. parsed-literal::
  
       face = domain boundary treated as a surface
       surf = surface elements = triangles in 3d, lines in 2d

* temp = temperature of the surface
  n\_sites = # of available adsorption sites per unit area (3D or 2D axisymmetric) or length (2D)
* adsp1,adsp2,... = list of species that can adsorb on surface


The reaction file(s) read by this command can also include the optional
per-reaction keywords *kisliuk* and *energy*\ , which modify how the
reaction rate constant is computed.  See the discussion of the reaction
file format below for details.

* *kisliuk* = scale the adsorption rate constant by the Kisliuk
    precursor-mediated sticking factor (only for adsorption reactions: AA,
    DA, LH1, LH3, CD)
* *energy* = scale the rate constant by an incident-energy and
    angle-dependent factor (only for CI)


**Examples:**


.. code-block:: SPARTA

   surf_react adsorb gs gs_react.surf nsync 10 surf 1000 6.022e18 O CO
   surf_react adsorb gs/ps gs_react.surf ps_react.surf nsync 1 face 300 3e9 O

**Description:**

Define a model for surface chemistry reactions to perform when
particles collide with surface elements or the global boundaries
(faces) of the simulation box, which enables the particles to adsorb
to the surface.  This model also has an option to encode chemical
reactions that can occur on the surface itself.

One or more models can be defined and assigned to different surfaces
or simulation box boundaries via the :doc:`surf\_modify <surf_modify>` or
:doc:`bound\_modify <bound_modify>` commands.  See `Section 6.9 <Section_howto.html#howto_9>`_ for more details of how SPARTA defines
surfaces as collections of geometric elements, triangles in 3d and
line segments in 2d.  Also see the :doc:`react <react>` command for
specification of a gas-phase chemistry reaction model.

The per-surface element species state computed and updated by this
command can be output via the :doc:`dump surf <dump>` command, using the
*s\_name* syntax to output any of the 5 custom surface state variables
created by this surface reaction model.  They are as follows:

* nstick\_species = per-surf array with per-species counts
* nstick\_total = per-surf vector with total count of all species
* area = per-surf area vector
* weight = per-surf weight vector
* tau = per-surf time-counter vector (see below)

See the examples/surf\_react\_adsorb dir for scripts that use this
surface reaction model.

The ID for a surface reaction model is used to identify it in other
commands.  Each surface reaction model ID must be unique.  The ID can
only contain alphanumeric characters and underscores.

In this *adsorb* style, gas particles can adsorb on the surface.
Adsorbed particles can then undergo reactions with other adsorbed
particles as well as with new gas-phase particles that strike the
surface.  Each surface element stores its "state" for the counts of
different particle species currently adsorbed on the element, which
alters the probability for future reactions to take place.

When a particle adsorbs on the surface, a gas particle is deleted and
the number of adsorbed particles of that particular species is
incremented.  When a particle desorbs from the surface, a new gas
particle is created and the surface count is decremented.  The exact
location of the adsorbed particles is not stored; they are assumed to be
uniformly distributed across the surface element.

For a 2d axisymmetric model, the area of a line element or box face is
the area of the surface it sweeps out when revolved around the :math:`y = 0`
axis, the same area that the :doc:`compute surf <compute_surf>` and
:doc:`fix emit/face <fix_emit_face>` commands use.  Desorbed particles
are placed uniformly over that revolved area.

One of three options is specified by the *model* keyword: *gs* or *ps*
or *gs/ps*\ .  This specifies one of two types of reactions to perform,
or both in the *gs/ps* case.

Gas-surface (GS) reactions involve both gas-phase and adsorbed/bulk
species as reactants.  Hence GS reactions occur when gas particles
collide with the surface.  Pure-surface (PS) reactions involve only
adsorbed/bulk reactants and do not include any gas-phase atoms or
molecules.  They are performed once every *Nsync* timesteps based on
the current surface coverage of the various adsorbed species.
Gas particles created by PS reactions are added at the end of the
timestep, as if desorbed at a random time during it.  In the next
timestep each one moves for that remainder of the timestep plus the
full timestep, starting from a random point on the surface element or
box face it desorbs from.  With *Nsync* > 1 the PS reactions of
*Nsync* timesteps are performed at once, so desorption lags by about
*Nsync*/2 timesteps on average.  In its first move a particle desorbed
from a surface element does not collide with that element again until
it leaves the grid cell or collides with another surface element.  With
distributed surfaces, see the :doc:`global surfs <global>` command,
load balancing or grid adaptation on the timestep the particle
desorbed removes this exclusion.

For GS reactions, when a particle collides with a surface element or
boundary, the list of all reactions possible with that species as the
reactant is looped over.  A probability for each reaction is
calculated, using the formulas discussed below, and a random number is
used to decide which reaction (if any) takes place.  A check is made
that the sum of probabilities for all possible reactions is <= 1.0,
which should normally be the case if reasonable reaction coefficients
are defined.

For PS reactions, a time counter algorithm is used.  Each reaction has
a time counter *tau* that is increased by a value of *nsync\*timestep*
if all the reactants are available.  The rate for each reaction *R* is
computed based on the specified reaction rate constants as well as the
surface coverage of the reactants. The product of the rate *R* and
time counter *tau* is normalized to obtain the probability for each of
reaction; and a random number is used to decide which reaction occurs.
The chosen reaction is performed and its time counter is modified as
follows:

.. math::

   \tau_{i} = \tau_{i} + \frac{log(Rn)}{R_{i}}

Next the rates and probabilities of each reaction are recomputed
from the surface coverage left by the reactions performed so far,
and a new reaction is chosen based on these probabilities and
performed.  This process is repeated till the probability of all the
reactions reaches zero, so the reactions of one interval never use
more surface species than are adsorbed.  When a reaction uses up its
reactants, or its rate is not positive (SB at full coverage), its time
counter waits until it has a positive rate again and then restarts
with a fresh exponential waiting time,
:math:`\tau_{i} = (1 + \ln U)/R_{i}`, with :math:`U` a uniform random
number in (0,1) and :math:`R_{i}` the new rate, plus *Nsync* timesteps
if this happens in a later interval.  A waiting counter holds the
value -1.0e300 in the *tau* custom attribute and in restart files.
A detailed description can be found in Swaminathan Gopalan *et
al.* `(SG18) <#SG18>`_.


----------


The infile argument(s) specify one or two filenames which contain a
list of GS or PS reactions and their associated parameters.  Two files
must be specified for the *gs/ps* model: a GS file first and a PS file
second.

The reactions are read into SPARTA and stored as a list.  Each time a
simulation is run the list is scanned, and only active reactions are
flagged.  In order for a reaction to be active, all the reactants and
all the products must be currently defined as species-IDs; and also
all the surface reactants and products must be present within the list
of species that are allowed to adsorb on the surface.  The list of
surface species is provided at the end of the surf\_react adsorb
command via the adsp1, adsp2, etc arguments.

Note that this means the reaction file(s) can contain more reactions
than are used in a particular simulation.

As explained below each reaction has a specified probability between
0.0 and 1.0.  That probability is used to choose which reaction (if
any) is performed.

The format of either a GS or PS reaction file is as follows.  Comments
or blank lines are allowed in the file.  Comment lines start with a
"#" character.  All other entries must come in 2 or more lines with
values separated by whitespace in the following format


.. parsed-literal::

   R1(g) + R2(s) + R3(b) --> P1(g) + P2(s) + P3(b)
   reaction-type reaction-style C1 C2 ... 
   scattering-model args

The first line is a text-based description of a single reaction. R1,
R2, and R3 are the reactants; while P1, P2, and P3 are the products
listed as a :doc:`species <species>` IDs.  The phase of the reactants
and products are species in the brackets immediately following the
species ID (no space).  It can be one of the following


.. parsed-literal::

   (g) - gas phase = gas particle striking or scattering from the surface
   (s) - surface phase = adsorbed particle present on the surface
   (b) - bulk phase = material which the surface is made of

For a GS reaction, R1 must be a gas-phase reactant.  I.e. the particle
species that collides with the surface/boundary.  For a PS reaction,
R1 must be an adsorbed or bulk-phase species.

Individual reactants and products must be separated by whitespace and
a "+" sign. The left-hand and right-hand sides of the equation must be
separated by whitespace and "-->".  The *type* of each reaction is a
string of characters (upper or lower case).  The different types of GS
and PS reactions are described below.


----------


The allowed types for GS reactions is as follows:

* AA = Associative Adsorption
* DA = Dissociative Adsorption
* LH1 = Langmuir-Hinshelwood mechanism of type 1
* LH3 = Langmuir-Hinshelwood mechanism of type 3
* CD = Condensation reaction
* ER = Eley-Rideal mechanism
* CI = Collision-induced reaction

An associative adsorption (AA) reaction means that R1(g) adsorbs on the
surface to form P1(s) when it collides with the surface/boundary.

A dissociative adsorption (DA) reaction means that R1(g) dissociates
when it collides with the surface/boundary. One or more of the
dissociated products can adsorb on the surface and the rest of them
scatter as gas-phase products.

A Langmuir-Hinshelwood reaction of type 1 (LH1) means that R1(g)
adsorbs on the surface when it collides with the surface/boundary, and
reacts quickly with the adsorbed species R2(s) or bulk-phase species
R2(b) on the surface to form gas-phase product P1(g).

A Langmuir-Hinshelwood reaction of type 3 (LH3) means that R1(g)
adsorbs on the surface when it collides with the surface/boundary, and
reacts quickly with the adsorbed species R2(s) or bulk-phase species
R2(b) on the surface to form adsorbed product P1(s).

A condensation reaction (CR) means that R1(g) coalesces with the bulk
material with which the surface is made of, when it collides with the
surface/boundary to form bulk-phase product P1(b).

An Eley-Rideal (ER) reaction means that R1(g) reacts quickly with
adsorbed species R2(s) or bulk species R2(b) when it collides with the
surface/boundary to form gas-phase product P1(g).

A collision-induced (CI) reaction means that R1(g) causes the
desorption of adsorbed species R2(s) when it collides with the
surface/boundary to form gas-phase products P1(g) (same species as
R2). The incident gas-phase particle can either adsorb P2(s) or
scatter from the surface P2(g) post collision.

A detailed description of the various types of reactions can be found
in Swaminathan Gopalan *et al.* `(SG18) <#SG18>`_.  Here is a table of
examples for each type of GS reaction.

.. list-table::
   :header-rows: 1
   :widths: 10 40 50

   * - Symbol
     - Reaction type
     - Examples
   * - AA
     - Associative Adsorption
     - | :math:`O(g) \longrightarrow O(s)`
       | :math:`O_2(g) \longrightarrow O_2(s)`
   * - DA
     - Dissociative Adsorption
     - | :math:`O_2(g) \longrightarrow O(s) + O(g)`
       | :math:`O_2(g) \longrightarrow 2O(s)`
   * - LH1
     - Langmuir-Hinshelwood type 1
     - | :math:`O(g) + O(s) \longrightarrow O_2(g)`
       | :math:`O(g) + C(b) \longrightarrow CO(g)`
   * - LH3
     - Langmuir-Hinshelwood type 3
     - | :math:`O(g) + O(s) \longrightarrow O_2(s)`
       | :math:`O(g) + C(b) \longrightarrow CO(s)`
   * - CD
     - Condensation
     - :math:`C_3(g) \longrightarrow 3C(b)`
   * - ER
     - Eley-Rideal
     - :math:`CO(g) + O(s) \longrightarrow CO_2(g)`
   * - CI
     - Collision Induced
     - | :math:`O(g) + CO(s) \longrightarrow CO(g) + O(s)`
       | :math:`Ar(g) + O(s) \longrightarrow O(g) + Ar(g)`


----------


The allowed types for  PS reactions is as follows:

* DS = Desorption reaction
* LH2 = Langmuir-Hinshelwood mechanism of type 2
* LH4 = Langmuir-Hinshelwood mechanism of type 4
* SB = Sublimation reaction

A desorption reaction (DR) means that R1(s) desorbs from the surface
to form P1(g) whose final velocities are determined by the provided
scattering model.

A Langmuir-Hinshelwood reaction of type 2 (LH2) means that R1(s)
adsorbed on the surface reacts with another adsorbed species R2(s) or
bulk-phase species R2(b) on the surface to form gas-phase product
P1(g).

A Langmuir-Hinshelwood reaction of type 4 (LH4) means that R1(s)
adsorbed on the surface reacts with another adsorbed species R2(s) or
bulk-phase species R2(b) on the surface to form adsorbed product
P1(s).

A sublimation reaction (SR) means that R1(b), the bulk material
undergoes a transformation from solid to gas, to form gas-phase
product P1(g).

A detailed description of the various types of reactions can be found
in Swaminathan Gopalan *et al.* `(SG18) <#SG18>`_.  Here is a table of
examples for each type of PS reaction.

.. list-table::
   :header-rows: 1
   :widths: 10 40 50

   * - Symbol
     - Reaction type
     - Examples
   * - DS
     - Desorption
     - | :math:`O(s) \longrightarrow O(g)`
       | :math:`O_2(s) \longrightarrow O_2(g)`
   * - LH2
     - Langmuir-Hinshelwood type 2
     - | :math:`N(s) + O(s) \longrightarrow NO(g)`
       | :math:`O(s) + C(b) \longrightarrow CO(g)`
   * - LH4
     - Langmuir-Hinshelwood type 4
     - | :math:`N(s) + O(s) \longrightarrow NO(s)`
       | :math:`O(s) + C(b) \longrightarrow CO(s)`
   * - SB
     - Sublimation
     - :math:`3C(b) \longrightarrow C_3(g)`


----------


The *style* of each reaction is a single character (upper or lower
case) with the following meaning:

* S = Simple
* A = Arrhenius

IMPORTANT: The style of the reaction determines how many reaction
coefficients are listed as C1, C2, etc, and how they are interpreted
by SPARTA.

For S = Simple style, there is a single coefficient:


.. parsed-literal::

   C1 = direct value for the reaction rate constant

For A = Arrhenius style, there are three coefficients:


.. parsed-literal::

     A = pre-expoential factor 
     b = temperature exponent 
     Ea = activation energy for the reaction

The reaction rate constant is calculated in the following manner:

.. math::

   K_{arrhenius}(T)  =  A T^b e^{-Ea/T }

For all the reactions types which includes adsorption - AA, DA, LH1,
LH3, and CD; the user must specify the number of species that adsorb
on the surface for the reaction as a argument after the reaction rate
coefficients

Additional optional keywords for GS reactions can be used to define
the reaction rate constant.  These are *kisliuk*\ : proposed by Kisliuk
`(Kisliuk57) <#Kisliuk57>`_; and *energy*\ : proposed by Beckerle *et al.*
`(Beckerle89) <#Beckerle89>`_.

*kisliuk* args = A\_k B\_k Ea\_k (only for reactions which includes adsorption - AA, DA, LH1, LH3, and CD)

.. parsed-literal::

     A_k = pre-expoential factor
     B_k = temperature exponent
     Ea_k = activation energy for the adsorption

.. math::

   K_{kisliuk}(T)  =  A_k T^b_k e^{-Ea_k/T }
   K_{reac} = K_{arrhenius} * \frac{1-\Theta}{1-\Theta+K_{kisliuk}\Theta}

*energy* args = m n (only for CI)

.. parsed-literal::

     m = energy exponent
     n = polar angle exponent

.. math::

   K_{reac} = K_{arrhenius} * \left(E_{i}\right)^{m} * cos^{n}\left(\theta\right)

The final rate of the reaction is computed by the product of the
reaction rate constant and the surface coverage of all the adsorbed
reactants. The reaction probability is obtained by normalized all the
reaction rates. A detailed description can be found in Swaminathan
Gopalan *et al.* `(SG18) <#SG18>`_.

Note that adsorption events are accumulated against the surface state
stored at the most recent sync, so the influx of an entire *Nsync*
window can adsorb more particles on a face or surface element than the
*n\_sites* value gives it room for.  When that happens, the coverage
which scales the adsorption reactions is clamped at one, so that those
reactions stop until the coverage drops, and a warning is printed the
first time it happens.  Since the stored count of adsorbed particles is
then larger than the number of sites, which is not physical, the run
should be repeated with a smaller *Nsync* or *fnum*\ , or a larger
*n\_sites* value.


----------


If there are gas-phase products, there is an option to specify the
model used to compute how the particle(s) scatter from the surface for
this reaction.  This will override the surface collision model
assigned to the surface element using the
:doc:`surf\_collide <surf_collide>` command.  If no reaction-specific
scattering model is desired, specify a *NULL* value.

Any of the following surface collision models can be used: *specular*\ ,
*diffuse*\ , *adiabatic*\ , *cll*\ , *impulsive*\ , *td*\ .  The scattering
model style and its corresponding arguments are specified in the line
following the reaction-style.  If there are two gas-phase products,
two lines (for the first and second particle) can be specified.  The
arguments for the different surface scattering models are the same as
specified in the :doc:`surf\_collide <surf_collide>` command.

For a particle desorbed by a PS reaction, or scattered by the
model of a GS reaction, the per-particle attributes of fixes such as
:doc:`fix vibmode <fix_vibmode>` (vibrational mode levels) and
:doc:`fix ambipolar <fix_ambipolar>` (ion flag and electron velocity)
are set at the wall temperature of the scattering model used for it,
i.e. the reaction's model or, for a PS reaction without one, the
surface's :doc:`surf\_collide <surf_collide>` model, or at *temp* if
that model has no wall temperature, e.g. *specular* or *adiabatic*.
For a species with more than one vibrational mode, fix vibmode
samples the mode levels at that temperature and sets the vibrational
energy to their sum, also for a model without a wall temperature;
the *cll* model sets the levels itself, see :doc:`surf\_collide
<surf_collide>`, and they are kept.


----------


**Output info:**

All the surface reaction models calculate a global vector of values.
The values can be used by the :doc:`stats\_style <stats_style>` command
and by :doc:`variables <variable>` that define formulas.  The latter
means they can be used by any command that uses a variable as input,
e.g. the :doc:`fix ave/time <fix_ave_time>` command.  See `Section 6.4 <Section_howto.html#howto_4>`_ for an overview of SPARTA output
options.

This *adsorb* style compute a vector of length 2 + 2\*nlist.  Nlist is
the sum of both the GS and PS reactions listed in the file(s) read as
input.  Note that this count includes all reactions in the files, not
just the ones flagged as active for a particular simulation.

The first element of the vector is the count of particles that
performed surface reactions for surface elements assigned to this
reaction model during the current timestep. The second element is the
cumulative count of particles that have performed reactions since the
beginning of the current run.  The next nlist elements are the count
of each individual reaction that occurred during the current timestep.
The final nlist elements are the cumulative count of each individual
reaction since the beginning of the current run.


----------


Styles with a *kk* suffix are functionally the same as the
corresponding style without the suffix.  They have been optimized to
run faster, depending on your available hardware, as discussed in the
:doc:`Accelerating SPARTA <Section_accelerate>` section of the manual.
The accelerated styles take the same arguments and should produce the
same results, except for different random number, round-off and
precision issues.

These accelerated styles are part of the KOKKOS package. They are only
enabled if SPARTA was built with that package.  See the `Making SPARTA <Section_start.html#start_3>`_ section for more info.

You can specify the accelerated styles explicitly in your input script
by including their suffix, or you can use the `-suffix command-line switch <Section_start.html#start_7>`_ when you invoke SPARTA.

See the :doc:`Accelerating SPARTA <Section_accelerate>` section of the
manual for more instructions on how to use the accelerated styles
effectively.


----------


**Restrictions:**

If the following conditions are met:

* this reaction model is assigned to surface elements
* on-surface PS reactions are defined
* surface elements are distributed across processors
* the :doc:`fix balance <fix_balance>` or :doc:`fix adapt <fix_adapt>` command is used

then the timesteps on which balancing or grid adaptation are performed
must be multiples of *Nsync*\ .  This is because surfaces are
re-assigned to processors due to the change in the grid assignment to
processors and the per-surface *tau* values must be updated
appropriately when that occurs.

**Related commands:**

:doc:`surf\_react <surf_react>`, :doc:`react <react>`, 
:doc:`surf\_modify <surf_modify>`,
:doc:`bound\_modify <bound_modify>`,

**Default:** none


----------


.. _SG18:

.. raw:: html

   <span id="SG18"></span>



**(SG18)** K. Swaminathan Gopalan, "Development of a detailed surface
chemistry framework in DSMC", AIAA Aerospace Sciences Meeting, Jan
(2018).

.. _Kisliuk57:

.. raw:: html

   <span id="Kisliuk57"></span>



**(Kisliuk57)** P. Kisliuk, "The sticking probabilities of gases
chemisorbed on the surfaces of solids", Journal of Physics and
Chemistry of Solids, vol. 3, no. 1-2, pp. 95-101, 1957.

.. _Beckerle89:

.. raw:: html

   <span id="Beckerle89"></span>



**(Beckerle89)** J. Beckerle, A. Johnson, and S. Ceyer, "Observation and
mechanism of collision-induced desorption: CH4 on Ni (111)", Physical
Review Letters, vol. 62, no. 6, p. 685, 1989.


.. _sws: https://sparta.github.io
.. _sd: Manual.html
.. _sc: Section_commands.html
