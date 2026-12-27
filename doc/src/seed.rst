.. index:: seed

seed command
============

**Syntax:**


.. code-block:: SPARTA

   seed Nvalue

* Nvalue = seed for a random number generator (positive integer)

**Examples:**


.. code-block:: SPARTA

   seed 5838959

**Description:**

This command sets the random number seed for a master random number
generator.  This generator is used by SPARTA to initialize auxiliary
random number generators, which in turn are used for all operations in
the code requiring random numbers.  This means you can effectively run
a statistically-independent simulation by simply changing this single
seed.

The various random number generators used in SPARTA are portable,
which means they produce the same random number streams on any
machine.  The auxiliary generators are xoshiro256++ generators of
`Blackman and Vigna <#Blackman21>`_, with a period of
2\ :sup:`256`\ -1.  Those whose numbers must differ between processors
have a different stream on each.  The KOKKOS package draws random
numbers on the device from the generators of the Kokkos library instead,
unless SPARTA was built with SPARTA_KOKKOS_EXACT.

This command is required to perform a SPARTA simulation.

**Restrictions:** none

**Related commands:** none

**Default:** none


----------


.. _Blackman21:

.. raw:: html

   <span id="Blackman21"></span>



**(Blackman21)** D. Blackman and S. Vigna, "Scrambled Linear
Pseudorandom Number Generators," ACM Transactions on Mathematical
Software, 47, 36 (2021). DOI 10.1145/3460772


.. _sws: https://sparta.github.io
.. _sd: Manual.html
.. _sc: Section_commands.html
