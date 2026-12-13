#include "readGravitationalAcceleration.H"
#include "readhRef.H"
#include "gh.H"

// The two phases on one mixture pressure equation: the liquid and the
// bubbles, the forces between them, the pressure and the state of their
// coupling over the step (bubbleSystem)
bubbleSystem fluid(mesh, g, gh, ghf, pimple.dict());

continuousPhase& liquid = fluid.liquid();
dispersedPhase& bubbles = fluid.bubbles();

// The exchanges of energy and mass between the phases over the step: the
// models built from phaseProperties and the boundary conditions that heat
// the liquid or make bubbles (bubbleSources)
bubbleSources sources(fluid);
