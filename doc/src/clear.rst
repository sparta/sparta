.. index:: clear

clear command
=============

**Syntax:**


.. code-block:: SPARTA

   clear

**Examples:**


.. parsed-literal::

   (commands for 1st simulation)
   clear
   (commands for 2nd simulation)

**Description:**

This command deletes all atoms, restores all settings to their default
values, and frees all memory allocated by SPARTA.  Once a clear
command has been executed, it is almost as if SPARTA were starting
over, with only the exceptions noted below.  This command enables
multiple jobs to be run sequentially from one input script.

These settings are not affected by a clear command: the working
directory (:doc:`shell <shell>` command), log file status
(:doc:`log <log>` command), echo status (:doc:`echo <echo>` command), and
input script variables (:doc:`variable <variable>` command).

Python functions defined by the :doc:`python <python>` command are
deleted by a clear command.  Python-style variables are not, but they
cannot be evaluated until their Python function is defined again.

**Restrictions:** none

**Related commands:** none

**Default:** none


.. _sws: https://sparta.github.io
.. _sd: Manual.html
.. _sc: Section_commands.html
