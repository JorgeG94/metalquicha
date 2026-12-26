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
     - ``none``, ``langevin``, ``bussi``, ``nose-hoover``, ``andersen`` or
       ``berendsen``
   * - ``thermostat_temperature``
     - ``temperature``
     - Kelvin
   * - ``relaxation_time``
     - ``100.0``
     - Femtoseconds. How quickly the thermostat acts
   * - ``thermostat_final_temperature``
     - ``thermostat_temperature``
     - Kelvin. Reached linearly at ``steps``
   * - ``chain_length``
     - ``3``
     - Thermostats in a ``nose-hoover`` chain
   * - ``barostat``
     - ``none``
     - ``none``, ``crescale``, ``mttk`` or ``berendsen``. Needs a periodic cell
   * - ``pressure``
     - ``1.0``
     - Bar
   * - ``barostat_time``
     - ``500.0``
     - Femtoseconds. How quickly the volume relaxes
   * - ``compressibility``
     - ``4.5e-5``
     - 1/bar. Not for ``mttk``
   * - ``confinement_radius``
     - none
     - Angstrom. A soft wall around a cluster in vacuum
   * - ``confinement_force_constant``
     - ``1.0``
     - kcal/mol/Angstrom\ :sup:`2`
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
   * - ``refresh_terms``
     - ``0``
     - Fragmented runs only: choose the list again every so many steps. ``0`` is
       never

A setting whose thermostat, barostat or wall is missing is an error, since it would
not be used. So is a negative temperature, or a relaxation time that is not positive.

Choosing an ensemble
--------------------

The thermostat and the barostat decide it together:

.. list-table::
   :header-rows: 1
   :widths: 14 30 30 26

   * - Ensemble
     - ``thermostat``
     - ``barostat``
     - Needs a cell
   * - NVE
     - ``none``
     - ``none``
     - no
   * - NVT
     - any other
     - ``none``
     - no
   * - NPH
     - ``none``
     - ``mttk``
     - yes
   * - NPT
     - any other
     - ``crescale``
     - yes
   * - NPT
     - ``nose-hoover``
     - ``mttk``
     - yes

Good defaults are ``bussi`` for constant temperature and ``bussi`` with
``crescale`` for constant temperature and pressure.

The centre of mass is held at rest, which leaves ``3N - 3`` degrees of freedom to
measure the temperature over. Overall rotation is left in.

Thermostats
~~~~~~~~~~~

Without one the integrator is velocity Verlet and the total energy is conserved.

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

``nose-hoover``
    A chain of ``chain_length`` thermostats (Martyna, Tuckerman, Tobias and Klein,
    1996). Deterministic and time reversible. ``relaxation_time`` sets the period
    of the thermostat's own oscillation, ``2 pi`` times as long; keep it well above
    ten timesteps. A small or stiff molecule may not be sampled properly even with
    a chain, and ``langevin`` is safer there.

``andersen``
    Each atom's velocity is drawn afresh at random, once per ``relaxation_time`` on
    average (Andersen, 1980). Samples the canonical ensemble; destroys the
    dynamics.

``berendsen``
    Weak coupling (Berendsen and others, 1984). Brings a system to temperature
    smoothly, but its fluctuations belong to no ensemble. For equilibration only,
    and the log says so.

``thermostat_final_temperature`` changes the target linearly, from
``thermostat_temperature`` at the start to this value at ``steps``: heating, or
simulated annealing. Works with every thermostat. The ramp is always spread over all of
``steps``, so continuing a finished one with more steps moves the target back, and the
log warns of it. To hold the temperature reached, continue with that as
``thermostat_temperature`` and without ``thermostat_final_temperature``.

Barostats
~~~~~~~~~

They change the volume of the cell and keep its shape.

``crescale``
    Stochastic cell rescaling (Bernetti and Bussi, 2020). Samples constant pressure
    correctly with any thermostat and settles without oscillating. The usual
    choice.

``mttk``
    The piston of Martyna, Tobias and Klein. Deterministic. Alone it gives constant
    enthalpy; with ``nose-hoover`` it gives constant temperature and pressure. The
    volume oscillates about its mean, so start it from an equilibrated volume.

``berendsen``
    For equilibration only, as the thermostat of that name.

``compressibility`` is an estimate and sets only how fast ``crescale`` and
``berendsen`` move the volume. The instantaneous pressure of a small cell
fluctuates by thousands of bar; only its mean is meaningful.

.. _periodic-systems:

Periodic systems
----------------

A temperature needs no boundaries. A pressure does, and so does a liquid: a cluster
in vacuum has no volume, and a warm one evaporates. Give the box in the molecule:

.. code-block:: json

   "molecules": [{
     "xyz": "water64.xyz",
     "cell": [12.42, 12.42, 12.42],
     "fragments": [[0, 1, 2], [3, 4, 5]]
   }]

``cell`` is three numbers for the edges of a rectangular box, six for edges and
angles in degrees (``a b c alpha beta gamma``), or nine for the three vectors one
after another. Lengths are in the unit of the geometry.

Every molecule has to be whole: do not wrap atoms into the box one at a time. The
program never wraps them either, so the trajectory is continuous and distances
travelled can be read from it.

Two routes compute a periodic system, for ``Energy``, ``Gradient`` and
``Dynamics``:

A many-body expansion, with any method that has a gradient
    Each pair is computed at its nearest images, as an ordinary cluster. A dimer
    cutoff is required, and cannot be more than half the width of the box. No molecule
    may reach two copies of another either, so in practice the box has to be about twice
    the cutoff plus the size of a molecule. This is
    a *truncated* expansion and not a lattice sum: interactions past the cutoff are
    absent, along with everything the expansion leaves out. For polar molecules, and
    above all for ions, check the result against a longer cutoff in a larger box.

``gfn1`` and ``gfn2`` on the whole system
    The cell is handed to tblite, which sums over the lattice at the Gamma point.
    Without fragmentation and without an implicit solvent. This needs tblite 0.8.0 or
    newer: in earlier versions, the one metalquicha fetches by default included, the
    energy of a periodic cell is wrong, and the run is refused.

Everything else is refused by name: other expansions, cut bonds, counterpoise,
implicit solvents, Hessians and optimizations.

Leave room beyond that: molecules move, and a barostat shrinks the box. If one comes to
reach two copies of another on the way, the log warns, and a run with ``refresh_terms``
stops when it next chooses the fragments.

A gradient of a periodic system comes with ``strain_derivative`` in the output, the
derivative of the energy with respect to a strain of the box, in Hartree. The
pressure is ``(2K - trace)/(3V)``.

Holding a cluster together
--------------------------

``confinement_radius`` puts a soft wall around a cluster in vacuum: nothing inside
that distance of the centre of mass, and a spring of ``confinement_force_constant``
pulling back any atom outside it. The potential energy in the table includes it, and
``final_confinement_energy`` in the JSON says how much. Leave a few Angstrom beyond
the cluster, so the wall catches what evaporates and nothing else.

Checking a run
--------------

The table's last energy column is the *conserved energy*: potential plus kinetic,
less whatever the thermostat and barostat have put in. An exact integrator would hold it constant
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
    Coordinates, velocities, the cell, the thermostat's and barostat's own variables
    and the state of the random numbers. Replaced whole or not at all, so a job killed while writing still has the last one.

``output_<name>_dynamics.json``
    The mean temperature, pressure and volume, the conserved energy and the final
    geometry. After a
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
computed again. The velocities, the random numbers and the cell come from the file, so
``seed`` and the deck's ``cell`` are not used. ``temperature`` draws no velocities, but is
still the default of ``thermostat_temperature``.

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
none, or set ``refresh_terms`` to choose the list again every so many steps. A liquid
needs it, since its molecules change neighbours.

Each refresh costs one more gradient, and the energy jumps by the interactions gained
and lost. The jump is kept out of the conserved energy, which goes on measuring the
integration alone, and the sum of the jumps is ``term_refresh_energy`` in the JSON. Its
size is a measure of what the cutoff neglects: if it is not small, use a longer one.

In a periodic system the image of each molecule that a pair is computed at is frozen
with the list, and chosen again with it.

Fragments are bonded groups fixed by the deck. A proton that moves from one to
another is not reassigned.

..
   Hidden until effective fragments are announced:

   Effective fragments
   -------------------

   With ``"method": "efp2"`` every fragment moves as a rigid body, in the shape it
   has in the deck. Name the potentials as for an energy:

   .. code-block:: json

      "molecules": [{
        "xyz": "cluster.xyz",
        "fragments": [[0, 1, 2], [3, 4, 5]],
        "uniform_system": true,
        "fragment_potentials": "water.efp"
      }],
      "model": {"method": "efp2"}

   There are no bonds to stretch, so the timestep can be 1 to 2 fs. The temperature
   is measured over six degrees of freedom a molecule and three a single atom, less
   three for the centre of mass. Every thermostat works; ``andersen`` redraws a whole
   molecule at a time. A periodic cell, and so a barostat, is refused.

   Every atom has to be in one fragment. A molecule of two atoms, or with its atoms on
   one line, is refused, because its potential has an orientation about the axis that
   the atoms do not show.

Limits
------

- A barostat scales the whole cell. Its shape and angles do not change.
- No lattice sums for a fragmented periodic system: see :ref:`periodic-systems`.
- The number of atoms is constant; there is no grand canonical ensemble.
- No constraints on bonds to hydrogen.
- Standard atomic masses only; a deuterium cannot be named.
- ``system.checkpoint`` is refused. It describes one geometry.
