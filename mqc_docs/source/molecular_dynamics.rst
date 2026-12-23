Molecular Dynamics
==================

The ``Dynamics`` driver moves the nuclei by Newton's equations on the
Born-Oppenheimer surface of the method in the deck, computing one energy and
gradient at each step. ``MolecularDynamics``, ``MD`` and ``AIMD`` are accepted
spellings.

The integrator is part of this program, so every build has it.

Running one
-----------

.. code-block:: json

   {
     "schema": {"name": "water_md", "version": "1.0"},
     "molecules": [{
       "xyz": "water.xyz",
       "molecular_charge": 0,
       "molecular_multiplicity": 1
     }],
     "model": {"method": "gfn2"},
     "driver": "Dynamics",
     "keywords": {
       "aimd": {"timestep": 0.5, "steps": 2000, "temperature": 300.0}
     }
   }

Any method that produces a gradient can be used, fragmented or not, and on
several ranks. One that has none is refused at the first step, before any file is
written; :doc:`capabilities` lists which have one.

A trajectory is a loop *over* calculations, so it works for a single molecule from
an input deck. A multi-molecule deck, a Python session and the C API are refused by
name.

Keywords
--------

Everything under ``keywords.aimd``. Only ``steps`` has to be given.

.. list-table::
   :header-rows: 1
   :widths: 28 16 56

   * - Key
     - Default
     - Meaning
   * - ``steps`` (``nsteps``)
     - none
     - The step the trajectory ends at. A restarted run counts from the start of
       the trajectory, not from the restart
   * - ``timestep`` (``dt``)
     - ``1.0``
     - Femtoseconds. ``0.5`` is the usual choice with hydrogen present
   * - ``temperature`` (``initial_temperature``)
     - ``300.0``
     - Kelvin. The starting velocities are drawn at this temperature
   * - ``seed``
     - ``1``
     - Any integer. The same seed gives the same velocities and the same
       thermostat noise
   * - ``thermostat``
     - ``none``
     - ``none``, ``langevin`` or ``bussi``
   * - ``thermostat_temperature``
     - ``temperature``
     - Kelvin
   * - ``relaxation_time``
     - ``100.0``
     - Femtoseconds. How quickly the thermostat acts
   * - ``output_frequency`` (``output_freq``)
     - ``1``
     - Steps between frames of the trajectory and rows of the table
   * - ``restart_frequency``
     - ``1``
     - Steps between restart files. One is always written at the end
   * - ``restart``
     - none
     - A restart file to continue from. The path is relative to the directory the
       program runs in, which is where it writes them
   * - ``freeze_terms``
     - ``true``
     - Fragmented runs only: keep the starting geometry's list of terms

Setting ``thermostat_temperature`` or ``relaxation_time`` without a ``thermostat``
is an error, since neither would be used. So is a negative temperature, or a
relaxation time that is not positive.

Constant energy and constant temperature
----------------------------------------

Without a thermostat the integrator is velocity Verlet and the total energy is
conserved.

``bussi``
    Stochastic velocity rescaling (Bussi, Donadio and Parrinello, 2007). All the
    velocities are scaled by one factor, which samples the canonical ensemble and
    disturbs the dynamics little. The usual choice.

``langevin``
    Friction and noise on every atom (the BAOAB splitting of Leimkuhler and
    Matthews, 2013), with a friction of one over ``relaxation_time``. It couples to
    every mode, so it equilibrates a small or nearly harmonic molecule where one
    global factor may not. It also damps the motion, so do not read vibrational
    spectra or diffusion from it.

The centre of mass is held at rest, which leaves ``3N - 3`` degrees of freedom to
measure the temperature over. Overall rotation is left in.

Checking a run
--------------

The table's last energy column is the *conserved energy*: potential plus kinetic,
less whatever the thermostat has put in. An exact integrator would hold it constant
in every ensemble, so its drift is the error of the run. The log ends with the
largest distance it moved.

If it drifts, shorten the timestep first, then tighten ``keywords.scf.tolerance``.
An SCF that is not converged gives a gradient that is not quite the derivative of
the energy.

What a run leaves behind
------------------------

Named after the deck:

``output_<name>_trajectory.xyz``
    Written as the run goes. Extended xyz, coordinates in Angstrom, with the step,
    time, energies in Hartree and temperature as ``key=value`` pairs on each
    comment line.

``output_<name>_dynamics.restart``
    Coordinates, velocities and the state of the random numbers. Replaced whole or
    not at all, so a job killed while writing still has the last one.

``output_<name>_dynamics.json``
    The mean temperature, the conserved energy and the final geometry. After a
    restart the averages cover the steps since it.

There is no ``output_<name>.json``: that document describes one geometry.

Continuing a trajectory
-----------------------

Point ``restart`` at the file and run the same deck:

.. code-block:: json

   "aimd": {"timestep": 0.5, "steps": 2000, "temperature": 300.0,
            "restart": "output_water_md_dynamics.restart"}

The run goes on to step 2000 and extends the trajectory file of the deck's name.
Frames later than the restart file, which a killed job can leave, are dropped and
computed again. ``temperature`` and ``seed`` are not used: the velocities and the
random numbers come from the file.

On one thread the result is the trajectory an uninterrupted run would have given.
On several, the order of a sum varies from run to run, and trajectories separate
over time whether or not they were restarted.

The deck may differ from the one that wrote the file, to equilibrate with a cheap
method and sample with a better one. The program notices that the energy has
changed, says so, and measures the conserved energy from there.

If a gradient fails partway through an unfragmented run, the last complete step is
saved to the restart file before the run stops. A fragmented run cannot do this: a
fragment whose SCF does not converge ends the program at once, and the steps since the
last restart file are lost. At the default ``restart_frequency`` of 1 that is only the
step that failed. Raise it only where writing the file takes a noticeable part of a step.

Fragmented systems
------------------

The list of fragments is chosen at the starting geometry and kept, as it is for an
optimization (:doc:`geometry_optimization`). Screening again at every step would add
or remove a whole interaction whenever a pair crossed the cutoff, and the energy
would not be conserved.

Molecules move further in a trajectory than in an optimization. A pair that starts
outside the cutoff and drifts inside it is still left out, and the program warns the
first time it finds one. Use a cutoff longer than anything is likely to travel, or
none.

Fragments are bonded groups fixed by the deck. A proton that moves from one to
another is not reassigned.

Limits
------

- No periodic boundaries, so no barostat, and nothing holds a cluster together: a
  warm one evaporates.
- No constraints on bonds to hydrogen.
- Standard atomic masses only; a deuterium cannot be named.
- ``system.checkpoint`` is refused. It describes one geometry.
