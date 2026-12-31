# Internals

These functions are not part of the public interface and can change without notice. They are listed for developers
of MPIReco and of packages with parameters of their own: most of them select by dispatch what a step does for the
types of its parameters.

## Algorithms

```@docs
MPIReco.hostmodel
MPIReco.modelweights
MPIReco.recometa
```

## Preprocessing

```@docs
MPIReco.frametime
MPIReco.patchbackground
```

## Imaging models

```@docs
MPIReco.systembasis
MPIReco.lazytranspose
MPIReco.patchpositions
MPIReco.operatorkwargs
```

## Solvers and weights

```@docs
MPIReco.solvertype
MPIReco.framematrix
MPIReco.scaledterm
MPIReco.framecallbacks
MPIReco.Iterative.onparticles
MPIReco.inverseweights
```
