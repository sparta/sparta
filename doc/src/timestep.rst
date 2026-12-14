.. index:: timestep

timestep command
================

**Syntax:**


.. code-block:: SPARTA

   timestep dt

* dt = timestep size (time units)

**Examples:**


.. code-block:: SPARTA

   timestep 2.0 
   timestep 0.003

**Description:**

Set the timestep size for subsequent simulations.

Simulation time already elapsed is not changed by this command; only
steps run afterwards advance time by the new timestep size.

**Restrictions:** none

**Related commands:**

:doc:`run <run>`

**Default:**


.. code-block:: SPARTA

   timestep 1.0


.. _sws: https://sparta.github.io
.. _sd: Manual.html
.. _sc: Section_commands.html
