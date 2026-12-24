# Honours DEM extension

This branch, `honours-dem`, holds the PHANTOM discrete element method (DEM)
work for Apophis rubble-pile simulations. `main` remains the upstream
reference. [apophis-dem](https://github.com/TOADSILIKETHEM/apophis-dem)
supplies the simulation runner, the Blender renderer and the user guide; start
there if you want to run a flyby. Its releases name the tag of this fork that
they were tested with.

## Source provenance

`honours-dem` starts from `DEMsync-mia` at `91c9198cf`. It merges Mia Eng's
`ce4963ea3` (friction, bonds and clumps) with local critical-damping
corrections, torque-aligned spin and flyby corrections. Mia's follow-up
`6e5fec7f5`, which fixes grain-mass selection in `analysis_demshape`, is
included as its own commit.

Capabilities include particle and legacy sink DEM, friction, grain spin,
parallel bonds and clumps, settled-body loading, and hyperbolic encounters.
This is a proof of concept; validate it before using it for a new research
application.

## Build

With gfortran installed, run serially from this repository:

```bash
make SYSTEM=gfortran SETUP=solarsystem MAXPTMASS=3000
make SYSTEM=gfortran SETUP=solarsystem MAXPTMASS=3000 setup
make SYSTEM=gfortran SETUP=solarsystem MAXPTMASS=3000 analysis ANALYSIS=analysis_demshape.f90
make SYSTEM=gfortran SETUP=solarsystem MAXPTMASS=3000 moddump MODFILE="set_shape.f90 moddump_earthflyby.f90"
make SYSTEM=gfortran SETUP=solarsystem MAXPTMASS=3000 moddump MODFILE="moddump_clumps.f90"
make SYSTEM=gfortran SETUP=solarsystem MAXPTMASS=3000 moddump
```

Each `moddump` replaces `bin/phantommoddump`. The `make demtools` command in
`apophis-dem/sobol` runs these builds and saves the flyby and clump programs
under separate names. Avoid `make -j`: the Fortran module dependencies are
incomplete, so parallel builds can fail.

The `Honours DEM build` workflow checks that all six programs compile.

## Attribution and licence

PHANTOM's existing [licence](LICENSE) and contributor attribution remain.
The DEM work combines contributions by Max Boyle, Mia Eng and the wider
PHANTOM project.
