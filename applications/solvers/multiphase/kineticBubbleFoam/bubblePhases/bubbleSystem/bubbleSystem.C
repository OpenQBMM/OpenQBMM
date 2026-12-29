/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Alberto Passalacqua
-------------------------------------------------------------------------------
License
    This file is derivative work of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "bubbleSystem.H"
#include "fvCFD.H"
#include "PhaseCompressibleTurbulenceModel.H"
#include "constrainHbyA.H"
#include "fixedFluxPressureFvPatchScalarField.H"
#include "wedgeFvPatch.H"
#include "bitSet.H"
#include "FieldOps.H"
#include "presenceInterpolate.H"
#include "reconstructFlux.H"
#include "boundedDiffusionGradient.H"

// * * * * * * * * * * * * * * * * Static Functions  * * * * * * * * * * * * //

namespace Foam
{

//- The names of the phases of phaseProperties, the bubbles first
static wordList readPhaseNames(const IOdictionary& phaseProperties)
{
    const wordList phaseNames(phaseProperties.get<wordList>("phases"));

    if (phaseNames.size() != 2)
    {
        FatalIOErrorInFunction(phaseProperties)
            << "The phases are the bubbles and the liquid, (gas liquid), not "
            << phaseNames << nl << exit(FatalIOError);
    }

    return phaseNames;
}

} // End namespace Foam


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

bool Foam::bubbleSystem::initialisePhases()
{
    // The patches through which the pressure draws the bubbles in, where
    // the liquid does not enter
    boolList inflow(mesh_.boundary().size(), false);

    forAll(inflow, patchi)
    {
        inflow[patchi] = bubbles_.admitsInflow(patchi);
    }

    liquid_.setDispersedInflow(inflow);

    // The volume fraction of the liquid is what the bubbles leave of the
    // unit volume, on a restart as at a start, and its mass what the
    // restart wrote or the fraction times the density
    liquid_.setAlpha(bubbles_);

    return true;
}


void Foam::bubbleSystem::correctVolumeDeficit()
{
    volumeDeficit_ = 1 - bubbles_ - liquid_.alphaRho()/liquid_.rho();
}


void Foam::bubbleSystem::correctSingleShare()
{
    // The share of every cell on which the bubbles are the phase itself,
    // from the blending of the case on their volume fraction
    const dispersedPhase& bubbles = bubbles_;
    const continuousPhase& liquid = liquid_;

    const volScalarField nuBubblesShare(bubbles.thermo().nu());
    const volScalarField nuLiquidShare(liquid.thermo().nu());

    const interfacialTransfer::phaseState gasState
    (
        bubbles.name(),
        bubbles,
        bubbles,
        bubbles.d(),
        bubbles.U(),
        bubbles.rho(),
        nuBubblesShare,
        bubbles.residualAlpha(),
        1
    );

    const interfacialTransfer::phaseState liquidStateShare
    (
        liquid.name(),
        liquid,
        liquid,
        dLiquid_,
        liquid.U(),
        liquid.rho(),
        nuLiquidShare,
        liquid.residualAlpha(),
        1
    );

    singleShare_ = fluxBlending_->f1(gasState, liquidStateShare);

    // The share on which the bubbles coalesce and break up, that of the
    // models of the bubbles dispersed in the liquid
    sourceShare_ = 1 - sourceBlending_->f1(gasState, liquidStateShare);
}


void Foam::bubbleSystem::resolveVelocities()
{
    // The velocity after transport of a node that carries less than
    // resolvedShare of the bubbles of its cell. The monokinetic inversion
    // gives such a node an ill-conditioned velocity, the errors of the
    // moments of the other nodes amplified by the ratio of the weights.
    // It takes instead the velocity of its bubbles in the liquid, that of
    // the liquid plus their terminal slip U_s, from the drag balance
    //
    //     K_i(|U_s|) U_s = -grad(p) + rho_i g + div(tau_L)
    //
    // with K_i the drag per unit volume of the bubbles, taken at the volume
    // fraction residualAlpha and divided by it, so that it does not vanish
    // with the node. The velocity of the moments keeps the weight
    // resolvedWeight, the share of the node over resolvedShare up to one,
    // and the whole of it where the bubbles are the phase itself.
    const fvMesh& mesh = mesh_;
    const Time& runTime = mesh.time();
    const dispersedPhase& bubbles = bubbles_;
    const continuousPhase& liquid = liquid_;
    const label nNodes = nNodes_;

    const volScalarField nuLiquidResolved(liquid.thermo().nu());

    const interfacialTransfer::phaseState liquidStateResolved
    (
        liquid.name(),
        liquid,
        liquid,
        dLiquid_,
        liquid.U(),
        liquid.rho(),
        nuLiquidResolved,
        liquid.residualAlpha(),
        1
    );

    // The forces per unit volume of the bubbles other than the drag and
    // their weight, the same for every node: the cell gradient of p, which
    // carries the weight of the mixture, and the stress of the liquid per
    // unit volume of liquid (continuousPhase::divTau) where the bubbles are
    // dispersed in it
    const volVectorField forceResolved
    (
        (1 - singleShare_)*liquid.divTau() - fvc::grad(p_)
    );

    const volScalarField alphaResolved
    (
        IOobject("alphaResolved", runTime.timeName(), mesh),
        mesh,
        bubbles.residualAlpha()
    );

    const dictionary& pimpleDict = mesh.solutionDict().subDict("PIMPLE");

    const label maxSlipIter =
        pimpleDict.getOrDefault<label>("nTerminalSlipIterations", 50);

    const scalar slipTolerance =
        pimpleDict.getOrDefault<scalar>("terminalSlipTolerance", 1e-6);

    forAll(UTs_, nodei)
    {
        const volScalarField weight
        (
            1 - (1 - singleShare_)*(1 - bubbles.resolvedWeight(nodei))
        );

        if (gMin(weight.primitiveField()) >= 1)
        {
            continue;
        }

        const volScalarField nuNode(bubbles.nu(nodei));

        const volVectorField force
        (
            forceResolved + bubbles.rho(nodei)*g_
        );

        volVectorField Us
        (
            IOobject("Us", runTime.timeName(), mesh),
            mesh,
            dimensionedVector(dimVelocity, Zero)
        );

        // The balance by fixed-point iteration on the geometric mean of the
        // magnitudes of successive iterates, which converges for a drag
        // growing with the slip up to its cube; the plain iteration
        // oscillates for a drag proportional to the slip (Tomiyama's for
        // large bubbles). It stops where the largest relative difference of
        // the magnitude of the slip from that of its balance falls below
        // terminalSlipTolerance, or after nTerminalSlipIterations, of which
        // the user is warned
        scalar change = GREAT;

        for (label iter = 0; iter < maxSlipIter; iter++)
        {
            const volVectorField Uslip(liquid.U() + Us);

            const interfacialTransfer::phaseState slipState
            (
                bubbles.name(),
                alphaResolved,
                bubbles,
                bubbles.d(nodei),
                Uslip,
                bubbles.rho(nodei),
                nuNode,
                bubbles.residualAlpha(),
                nNodes
            );

            const volScalarField Ki
            (
                coefficients_.drag().K(slipState, liquidStateResolved)
               /alphaResolved
            );

            // A slip only where the node takes the velocity of its bubbles
            // and a drag holds them: none where the bubbles are the phase
            // itself, with no liquid around them
            change = 0;

            forAll(Us, celli)
            {
                if (weight[celli] >= 1 || Ki[celli] <= VSMALL)
                {
                    Us[celli] = Zero;
                    continue;
                }

                const vector Unext(force[celli]/Ki[celli]);

                if (iter == 0)
                {
                    Us[celli] = Unext;
                    change = GREAT;
                }
                else
                {
                    const scalar magNext = mag(Unext);

                    change =
                        max
                        (
                            change,
                            mag(magNext - mag(Us[celli]))/max(magNext, SMALL)
                        );

                    Us[celli] =
                        Foam::sqrt(mag(Us[celli])*magNext)
                       *Unext/max(magNext, SMALL);
                }
            }

            reduce(change, maxOp<scalar>());

            if (change < slipTolerance)
            {
                break;
            }
        }

        if (change >= slipTolerance)
        {
            WarningInFunction
                << "terminal slip of node " << nodei << " of "
                << bubbles.name() << " not converged in "
                << "nTerminalSlipIterations = " << maxSlipIter
                << " iterations, max change = " << change << endl;
        }

        UTs_[nodei] = weight*UTs_[nodei] + (1 - weight)*(liquid.U() + Us);
    }
}


void Foam::bubbleSystem::resolveLiquidVelocity()
{
    // The reference velocity of the liquid below its residual fraction,
    // to which the floor of its inertia relaxes it: the velocity of the
    // gas plus the terminal slip of the drops from the drag balance, as
    // resolveVelocities gives a node too small a share of its cell. With
    // the old velocity as the reference a mist above a surface stays where
    // it is, its weight in the mixture density and in the slip buoyancy of
    // the gas, no drag carrying it.
    const fvMesh& mesh = mesh_;
    const Time& runTime = mesh.time();
    const dispersedPhase& bubbles = bubbles_;
    const continuousPhase& liquid = liquid_;

    if (!ULResolvedPtr_.valid())
    {
        ULResolvedPtr_.reset
        (
            new volVectorField
            (
                IOobject("ULResolved", runTime.timeName(), mesh),
                liquid.U().oldTime()
            )
        );
    }

    volVectorField& ULResolved = ULResolvedPtr_();
    ULResolved = liquid.U().oldTime();

    // The fraction of the liquid from its transported mass, which decides
    // where the liquid is below residualAlpha
    const volScalarField alphaLiquid(liquid.alphaFromMass());

    const volScalarField alphaResolved
    (
        IOobject("alphaResolvedL", runTime.timeName(), mesh),
        mesh,
        liquid.residualAlpha()
    );

    const volScalarField nuLiquid(liquid.thermo().nu());
    const volScalarField nuGas(bubbles.thermo().nu());

    // The diameter of the gas floored where there is none: the blend of
    // the pair evaluates the gas dispersed too, whose coefficient divides
    // by its diameter, and that side has no weight where the liquid is
    // below its residual fraction
    const volScalarField dGas
    (
        "dGas",
        max(bubbles.d(), dimensionedScalar(dimLength, 1e-6))
    );

    const interfacialTransfer::phaseState gasState
    (
        bubbles.name(),
        bubbles,
        bubbles,
        dGas,
        bubbles.U(),
        bubbles.rho(),
        nuGas,
        bubbles.residualAlpha(),
        nNodes_
    );

    // The force on the drops besides the drag, per unit volume: the part
    // of the pressure gradient left once the hydrostatic gradient of the
    // mixture is taken out, reconstructed from the faces the flux of the
    // liquid is built on (nil on every face of a column at rest), the
    // weight of the drops against the mixture of their cell, and the
    // stress of the liquid by the share of the blend where it is
    // continuous, drops in the gas having no stress of a continuous
    // liquid. The cell gradient of p, from the linear face value of p
    // across the kink of a surface, gives the first gas cell a quarter of
    // the slip weight too little.
    const surfaceScalarField ghSnGradRhoRef
    (
        ghf_*fvc::snGrad(rho_)*mesh.magSf()
    );

    const volVectorField force
    (
        (1 - singleShare_)*liquid.divTau()
      + reconstructFlux
        (
            -fvc::snGrad(p_rgh_)*mesh.magSf() - ghSnGradRhoRef
        )
      + (liquid.rho() - rho_)*g_
    );

    volVectorField Us
    (
        IOobject("UsL", runTime.timeName(), mesh),
        mesh,
        dimensionedVector(dimVelocity, Zero)
    );

    // The fixed point of resolveVelocities, with its limits
    const dictionary& pimpleDict = mesh.solutionDict().subDict("PIMPLE");

    const label maxSlipIter =
        pimpleDict.getOrDefault<label>("nTerminalSlipIterations", 50);

    const scalar slipTolerance =
        pimpleDict.getOrDefault<scalar>("terminalSlipTolerance", 1e-6);

    scalar change = GREAT;

    for (label iter = 0; iter < maxSlipIter; iter++)
    {
        const volVectorField Uslip(bubbles.U() + Us);

        const interfacialTransfer::phaseState dropState
        (
            liquid.name(),
            alphaResolved,
            liquid,
            dLiquid_,
            Uslip,
            liquid.rho(),
            nuLiquid,
            liquid.residualAlpha(),
            1
        );

        const volScalarField K
        (
            coefficients_.drag().K(dropState, gasState)/alphaResolved
        );

        change = 0;

        forAll(Us, celli)
        {
            if
            (
                alphaLiquid[celli] >= liquid.residualAlpha().value()
             || K[celli] <= VSMALL
            )
            {
                Us[celli] = Zero;
                continue;
            }

            const vector Unext(force[celli]/K[celli]);

            if (iter == 0)
            {
                Us[celli] = Unext;
                change = GREAT;
            }
            else
            {
                const scalar magNext = mag(Unext);

                change =
                    max
                    (
                        change,
                        mag(magNext - mag(Us[celli]))/max(magNext, SMALL)
                    );

                Us[celli] =
                    Foam::sqrt(mag(Us[celli])*magNext)
                   *Unext/max(magNext, SMALL);
            }
        }

        reduce(change, maxOp<scalar>());

        if (change < slipTolerance)
        {
            break;
        }
    }

    if (change >= slipTolerance)
    {
        WarningInFunction
            << "terminal slip of " << liquid.name() << " not converged in "
            << "nTerminalSlipIterations = " << maxSlipIter
            << " iterations, max change = " << change << endl;
    }

    // Below its residual fraction the liquid takes the velocity of the gas
    // plus its terminal slip; the fraction is that of its mass, as the one
    // the floor of its inertia is set on
    forAll(Us, celli)
    {
        if (alphaLiquid[celli] < liquid.residualAlpha().value())
        {
            ULResolved[celli] = bubbles.U()[celli] + Us[celli];
        }
    }

    ULResolved.correctBoundaryConditions();
}


Foam::tmp<Foam::surfaceScalarField>
Foam::bubbleSystem::liquidPresenceShare() const
{
    // The fraction of the liquid from its mass on the two sides of every
    // face: the owner's and the neighbour's, the cell across on a coupled
    // patch and the patch value on the boundary that is not coupled
    const surfaceScalarField one
    (
        IOobject("one", mesh_.time().timeName(), mesh_),
        mesh_,
        dimensionedScalar(dimless, 1)
    );

    const volScalarField alphaLiquid(liquid_.alphaFromMass());
    const surfaceScalarField alphaOwn(presenceInterpolate(alphaLiquid, one));
    const surfaceScalarField alphaNei
    (
        presenceInterpolate(alphaLiquid, 0*one)
    );

    // The share of the owner side, continuous in the fractions, one half
    // where neither side holds the liquid
    const dimensionedScalar small(dimless, VSMALL);

    tmp<surfaceScalarField> tshare
    (
        (alphaOwn + 0.5*small)/(alphaOwn + alphaNei + small)
    );
    tshare.ref().setOriented(false);

    return tshare;
}


void Foam::bubbleSystem::singleFluxBlend
(
    const label nodei,
    surfaceScalarField& own,
    surfaceScalarField& nei
) const
{
    surfaceScalarField sOwn
    (
        IOobject("sOwn", mesh_.time().timeName(), mesh_),
        mesh_,
        dimensionedScalar(dimless, 0)
    );
    surfaceScalarField sNei(sOwn);
    sideValues(singleShare_, sOwn, sNei);

    const surfaceScalarField share(bubbles_.presenceShare(nodei));
    const surfaceScalarField single(share*own + (1 - share)*nei);

    own = (1 - sOwn)*own + sOwn*single;
    nei = (1 - sNei)*nei + sNei*single;
}


Foam::scalar Foam::bubbleSystem::bubblePressureCoNum() const
{
    // Before the first corrector of a run the coefficients of the bubble
    // pressure are not set, and the state read is not one the models can
    // be evaluated on (the drag of the terminal slip divides by fields the
    // first correction sets): the first step of a run is not bounded by
    // the bubble pressure
    if (!coefficients_.hasBubblePressure() || !bubblePressureSet_)
    {
        return 0;
    }

    // The speed of sound of the bubble phase, c_b^2 = G'(alpha) S, the
    // speed of a wave of the holdup under the bubble pressure where the
    // inertia of the bubbles holds them, in the measure of the Courant
    // number of the transport (half the sum of the face areas per unit
    // volume times the speed): the explicit face term contracts the
    // two-cell wave over the outer correctors by at most 4 Co_b^2
    const scalarField cb
    (
        sqrt
        (
            max(coefficients_.bubblePressureDG().primitiveField(), scalar(0))
           *max(coefficients_.bubblePressureS().primitiveField(), scalar(0))
        )
    );

    const scalarField sumMagSf
    (
        fvc::surfaceSum(mesh_.magSf())().primitiveField()
    );

    return
        0.5*gMax(cb*sumMagSf/mesh_.V().field())
       *mesh_.time().deltaTValue();
}


bool Foam::bubbleSystem::implicitBubblePressure() const
{
    return
        coefficients_.hasBubblePressure()
     && mesh_.solutionDict().subDict("PIMPLE").getOrDefault<bool>
        (
            "implicitBubblePressure",
            false
        );
}


Foam::tmp<Foam::surfaceScalarField>
Foam::bubbleSystem::bubblePressureCoefficient
(
    const PtrList<surfaceScalarField>& cOwns,
    const PtrList<surfaceScalarField>& cNeis,
    const surfaceScalarField& SDense
)
{
    // The coefficient of snGrad(alpha) |Sf| in the volume flux of the gas
    // the face term moves: the nodes' on the sides the pressure equation
    // counts them on, times the part of it the pressure equation realizes
    // at a fixed flux of the mixture (all of it before the first pressure
    // equation of a run), nil on the boundary that is not coupled
    const fvMesh& mesh = mesh_;
    dispersedPhase& bubbles = bubbles_;

    tmp<surfaceScalarField> tGamma
    (
        new surfaceScalarField
        (
            IOobject("GammaPb", mesh.time().timeName(), mesh),
            mesh,
            dimensionedScalar(dimArea/dimTime, 0)
        )
    );
    surfaceScalarField& Gamma = tGamma.ref();

    for (label nodei = 0; nodei < nNodes_; nodei++)
    {
        surfaceScalarField bOwn(zeroFaceField("countedPbOwn", nodei, dimless));
        surfaceScalarField bNei(zeroFaceField("countedPbNei", nodei, dimless));

        bubbles.countedFractions(nodei, bOwn, bNei);

        Gamma += (bOwn*cOwns[nodei] + bNei*cNeis[nodei])*SDense;
    }

    if (gasForceSharePtr_.valid())
    {
        Gamma *= gasForceSharePtr_();
    }

    forAll(mesh.boundary(), patchi)
    {
        if (!mesh.boundary()[patchi].coupled())
        {
            Gamma.boundaryFieldRef()[patchi] = Zero;
        }
    }

    return tGamma;
}


Foam::tmp<Foam::surfaceScalarField>
Foam::bubbleSystem::implicitBubblePressureGradient
(
    const PtrList<surfaceScalarField>& cOwns,
    const PtrList<surfaceScalarField>& cNeis,
    const surfaceScalarField& SDense
)
{
    // The holdup the bubble pressure acts on, solved implicitly:
    //
    // 1. alpha^0, the holdup the other fluxes of the last transport alone
    //    give, the bubble pressure they carried taken off;
    // 2. alpha^*, backward Euler in the holdup for the coefficient frozen,
    //
    //        (alpha^* - alpha^0)/dt - laplacian(f Gamma, alpha^*) = 0,
    //
    //    f Gamma the coefficient of snGrad(alpha) in the volume flux of the
    //    gas the face term moves, as the pressure equation realizes it;
    //    within the range of alpha^0 on any mesh, the non-orthogonal
    //    correction kept wherever it makes no extremum
    //    (boundedDiffusionGradient);
    // 3. the face term of the corrector takes the face gradient of that
    //    step, the flux of its solve: the pressure equation shares its push
    //    between the phases, as it shares the dispersion's, and the
    //    transport carries it, the moments explicit.
    const fvMesh& mesh = mesh_;
    dispersedPhase& bubbles = bubbles_;
    const dimensionedScalar deltaT(mesh.time().deltaT());

    // The bubble pressure the last transport carried: the volume flux of
    // the nodes on the fluxes it carried less that on the same fluxes
    // without the bubble pressure, each limited as the transport limits
    // them, so that the sides counted and the cut of the limiter are taken
    // as they were
    surfaceScalarField phiPb
    (
        IOobject("phiPbCarried", mesh.time().timeName(), mesh),
        mesh,
        dimensionedScalar(dimVolume/dimTime, 0)
    );

    if
    (
        transportedOwns_.size() == nNodes_
     && transportedPbOwns_.size() == nNodes_
    )
    {
        PtrList<surfaceScalarField> noPbOwns(nNodes_);
        PtrList<surfaceScalarField> noPbNeis(nNodes_);

        forAll(noPbOwns, nodei)
        {
            noPbOwns.set
            (
                nodei,
                new surfaceScalarField
                (
                    transportedOwns_[nodei] + transportedPbOwns_[nodei]
                )
            );
            noPbNeis.set
            (
                nodei,
                new surfaceScalarField
                (
                    transportedNeis_[nodei] + transportedPbNeis_[nodei]
                )
            );
        }

        bubbles.setNodeFaceFluxes(noPbOwns, noPbNeis);
        bubbles.limitFluxes();

        forAll(noPbOwns, nodei)
        {
            phiPb -= bubbles.nodeFlux(nodei);
        }

        bubbles.setNodeFaceFluxes(transportedOwns_, transportedNeis_);
        bubbles.limitFluxes();

        forAll(noPbOwns, nodei)
        {
            phiPb += bubbles.nodeFlux(nodei);
        }
    }

    const volScalarField alpha0
    (
        "alpha0Pb",
        bubbles + deltaT*fvc::div(phiPb)
    );

    const surfaceScalarField Gamma
    (
        "GammaPb",
        bubblePressureCoefficient(cOwns, cNeis, SDense)
    );

    // The holdup solved, zero gradient on the boundary that is not coupled,
    // where the coefficient is nil
    wordList patchTypes(mesh.boundary().size());

    forAll(patchTypes, patchi)
    {
        const word& type = mesh.boundaryMesh()[patchi].type();

        patchTypes[patchi] =
            polyPatch::constraintType(type)
          ? type
          : fvPatchFieldBase::zeroGradientType();
    }

    volScalarField alphaPb
    (
        IOobject
        (
            "alphaPb",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless, 0),
        patchTypes
    );

    alphaPb.primitiveFieldRef() = alpha0.primitiveField();
    alphaPb.correctBoundaryConditions();

    dictionary solverDict;

    if (const dictionary* dictPtr = mesh.solversDict().findDict("alphaPb"))
    {
        solverDict = *dictPtr;
    }
    else
    {
        solverDict.add("solver", "PCG");
        solverDict.add("preconditioner", "DIC");
        solverDict.add("tolerance", 1e-12);
        solverDict.add("relTol", 0.0);
    }

    const dictionary& pimpleDict = mesh.solutionDict().subDict("PIMPLE");

    tmp<surfaceScalarField> tsnGrad
    (
        boundedDiffusionGradient
        (
            alphaPb,
            Gamma,
            deltaT,
            solverDict,
            pimpleDict.getOrDefault<label>
            (
                "nImplicitBubblePressureCorrectors",
                20
            ),
            pimpleDict.getOrDefault<scalar>
            (
                "implicitBubblePressureTolerance",
                1e-6
            )
        )
    );

    Info<< "alphaPb: transported change max = "
        << gMax(mag(alpha0.primitiveField() - bubbles.primitiveField()))
        << ", implicit change max = "
        << gMax(mag(alphaPb.primitiveField() - alpha0.primitiveField()))
        << endl;

    forAll(mesh.boundary(), patchi)
    {
        if (!mesh.boundary()[patchi].coupled())
        {
            tsnGrad.ref().boundaryFieldRef()[patchi] = Zero;
        }
    }

    return tsnGrad;
}


void Foam::bubbleSystem::sideValues
(
    const volScalarField& f,
    surfaceScalarField& own,
    surfaceScalarField& nei
) const
{
    const surfaceScalarField one
    (
        IOobject("one", mesh_.time().timeName(), mesh_),
        mesh_,
        dimensionedScalar(dimless, 1)
    );

    own.dimensions().reset(f.dimensions());
    nei.dimensions().reset(f.dimensions());

    own = presenceInterpolate(f, one);
    nei = presenceInterpolate(f, 0*one);

    // The inner side of the boundary that is not coupled is the cell next
    // to it, the outer side the patch
    forAll(mesh_.boundary(), patchi)
    {
        if (!mesh_.boundary()[patchi].coupled())
        {
            own.boundaryFieldRef()[patchi] =
                f.boundaryField()[patchi].patchInternalField();
        }
    }

    own.setOriented(false);
    nei.setOriented(false);
}


Foam::tmp<Foam::surfaceScalarField> Foam::bubbleSystem::zeroFaceField
(
    const word& name,
    const label nodei,
    const dimensionSet& dims
) const
{
    tmp<surfaceScalarField> tf
    (
        new surfaceScalarField
        (
            IOobject
            (
                IOobject::groupName
                (
                    name,
                    IOobject::groupName(bubbles_.name(), Foam::name(nodei))
                ),
                mesh_.time().timeName(),
                mesh_
            ),
            mesh_,
            dimensionedScalar(dims, Zero)
        )
    );

    tf.ref().setOriented(dims == dimVolume/dimTime);

    return tf;
}


void Foam::bubbleSystem::onInternalFaces(surfaceScalarField& f) const
{
    forAll(mesh_.boundary(), patchi)
    {
        if (!mesh_.boundary()[patchi].coupled())
        {
            f.boundaryFieldRef()[patchi] = Zero;
        }
    }
}


void Foam::bubbleSystem::notOnFixedFluxPressure(surfaceScalarField& f) const
{
    forAll(mesh_.boundary(), patchi)
    {
        if
        (
            isA<fixedFluxPressureFvPatchScalarField>
            (
                p_rgh_.boundaryField()[patchi]
            )
        )
        {
            f.boundaryFieldRef()[patchi] = Zero;
        }
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::bubbleSystem::bubbleSystem
(
    const fvMesh& mesh,
    const uniformDimensionedVectorField& g,
    const volScalarField& gh,
    const surfaceScalarField& ghf,
    const dictionary& solutionDict
)
:
    IOdictionary
    (
        IOobject
        (
            "phaseProperties",
            mesh.time().constant(),
            mesh,
            IOobject::MUST_READ_IF_MODIFIED,
            IOobject::NO_WRITE
        )
    ),
    mesh_(mesh),
    phaseNames_(readPhaseNames(*this)),
    liquid_(mesh, *this, phaseNames_[1]),
    bubbles_(mesh, *this, phaseNames_[0]),
    phasesInitialised_(initialisePhases()),
    nNodes_(bubbles_.nNodes()),
    g_(g),
    gh_(gh),
    ghf_(ghf),
    fluxBlending_
    (
        interfacialTransfer::blendingMethod::New
        (
            subDict("blending").subDict("default"),
            phaseNames_
        )
    ),
    singleShare_
    (
        IOobject
        (
            "singleShare",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless, 0)
    ),
    sourceBlending_
    (
        interfacialTransfer::blendingMethod::New
        (
            subDict("blending").subDict
            (
                subDict("blending").found("populationBalance")
              ? "populationBalance"
              : "default"
            ),
            phaseNames_
        )
    ),
    sourceShare_
    (
        IOobject
        (
            IOobject::groupName("sourceShare", bubbles_.name()),
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless, 1)
    ),
    restart_
    (
        IOobject
        (
            "phiMix",
            mesh.time().timeName(),
            mesh,
            IOobject::MUST_READ
        ).typeHeaderOk<surfaceScalarField>(true)
    ),
    phiMix_
    (
        restart_
      ? surfaceScalarField
        (
            IOobject
            (
                "phiMix",
                mesh.time().timeName(),
                mesh,
                IOobject::MUST_READ,
                IOobject::AUTO_WRITE
            ),
            mesh
        )
      : surfaceScalarField
        (
            IOobject
            (
                "phiMix",
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            fvc::interpolate(liquid_)*liquid_.phi() + bubbles_.alphaPhi()
        )
    ),
    outflowRateSet_
    (
        IOobject
        (
            "outflowRate",
            mesh.time().timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ).typeHeaderOk<volScalarField>(true)
    ),
    outflowRate_
    (
        outflowRateSet_
      ? volScalarField
        (
            IOobject
            (
                "outflowRate",
                mesh.time().timeName(),
                mesh,
                IOobject::MUST_READ,
                IOobject::AUTO_WRITE
            ),
            mesh
        )
      : volScalarField
        (
            IOobject
            (
                "outflowRate",
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            mesh,
            dimensionedScalar(inv(dimTime), 0)
        )
    ),
    realizableDeltaTFactor_(GREAT),
    realizableDeltaTFactorSet_(false),
    dLiquid_
    (
        IOobject
        (
            IOobject::groupName("d", liquid_.name()),
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar
        (
            "d",
            dimLength,
            subDict(liquid_.name()).getOrDefault<scalar>("d", 0)
        )
    ),
    coefficients_(*this, phaseNames_, bubbles_, liquid_, dLiquid_),
    p_(liquid_.thermo().p()),
    pMin_("pMin", dimPressure, *this),
    p_rgh_
    (
        IOobject
        (
            "p_rgh",
            mesh.time().timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    ),
    pRefCell_(0),
    pRefValue_(0),
    rho_
    (
        IOobject
        (
            "rho",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        liquid_*liquid_.rho() + bubbles_*bubbles_.rho()
    ),
    dmdt_
    (
        IOobject
        (
            IOobject::groupName("dmdt", liquid_.name()),
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            found("interfaceComposition")
          ? IOobject::AUTO_WRITE
          : IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimDensity/dimTime, 0)
    ),
    dmdtdp_
    (
        IOobject
        (
            IOobject::groupName("dmdtdp", liquid_.name()),
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimDensity/dimTime/dimPressure, 0)
    ),
    pressureWorkShares_(bubbles_.energy() ? nNodes_ : 0),
    volumeDeficit_
    (
        IOobject
        (
            "volumeDeficit",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless, 0)
    ),
    UTs_(nNodes_),
    phiLastOwns_(nNodes_),
    phiLastNeis_(nNodes_),
    phiOldOwns_(nNodes_),
    phiOldNeis_(nNodes_),
    phiDragOldOwns_(nNodes_),
    HbyAs_(nNodes_),
    rAUs_(nNodes_),
    alpharAUfOwns_(nNodes_),
    alpharAUfNeis_(nNodes_),
    phiFOwns_(nNodes_),
    phiFNeis_(nNodes_),
    phiDragOwns_(nNodes_),
    phiDragNeis_(nNodes_),
    phiFaceOwns_(nNodes_),
    bubblePressureSet_(false)
{
    // The balances of the step hold for the Euler scheme: the liquid's
    // energy and species are closed per cell on backward Euler fluxes, the
    // work of the pressure is taken on the change of p over the step, and
    // the old-time fluxes are carried as the inertia on the faces. Another
    // ddt scheme would be integrated inconsistently, so it is refused.
    {
        const word ddtSchemeName(mesh.ddtScheme("default"));

        if (ddtSchemeName != "Euler")
        {
            FatalErrorInFunction
                << "kineticBubbleFoam integrates its step with the Euler "
                << "scheme: ddtSchemes default is " << ddtSchemeName
                << ", and must be Euler." << nl
                << exit(FatalError);
        }
    }

    Info<< "Creating interfacial transfer models\n" << endl;

    // A model of the liquid dispersed in the gas needs its diameter
    if
    (
        coefficients_.liquidDispersed()
     && subDict(liquid_.name()).getOrDefault<scalar>("d", 0) <= 0
    )
    {
        FatalIOErrorInFunction(*this)
            << "A model of " << liquid_.name() << " dispersed in "
            << bubbles_.name() << " is given, which needs the diameter d of "
            << liquid_.name() << " in its dictionary." << nl
            << exit(FatalIOError);
    }

    mesh.setFluxRequired(p_rgh_.name());

    // The cell that gives the pressure where no boundary does, and its
    // value
    setRefCell(p_, p_rgh_, solutionDict, pRefCell_, pRefValue_);

    // p_rgh, the pressure less the head of the mixture: at a fresh start
    // from p and the density of the mixture; on a restart as read, the one
    // the last corrector of the run took on its density, which the sources
    // of the step changed after it
    if (!restart_)
    {
        p_rgh_ = p_ - rho_*gh_;
    }

    // The old time of p_rgh, stored before the first corrector changes it:
    // the response of the phase change to the pressure (dmdtdp) takes the
    // change of p_rgh over the step. Every field a step takes an old time
    // of has one from its construction, given by the class that owns it;
    // otherwise the first step of a run would take the value a step
    // changed before asking for its old time as the old one.
    p_rgh_.oldTime();

    // The factor on the step up to which the transport of the bubbles is
    // realizable, as the step the restart is taken from left it: its scheme
    // measures it on the faces of its last transport, which a restart does
    // not have before its first step. An entry realizableCo, a Courant
    // number in the measure of the velocity abscissae, is not read: the
    // first step then takes the factor of the scheme.
    {
        IOobject transportIO
        (
            "bubbleTransport",
            mesh.time().timeName(),
            "uniform",
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        );

        if (transportIO.typeHeaderOk<IOdictionary>(true))
        {
            const IOdictionary transportDict(transportIO);

            if (transportDict.found("realizableDeltaTFactor"))
            {
                realizableDeltaTFactor_ =
                    transportDict.get<scalar>("realizableDeltaTFactor");
                realizableDeltaTFactorSet_ = true;
            }
            else if (transportDict.found("realizableCo"))
            {
                Info<< "Ignoring entry realizableCo in "
                    << transportDict.objectRelPath() << endl;
            }
        }
    }

    // Per node and side of the faces: the flux of the node at the last
    // corrector, the flux of its velocity before the first; and the part
    // of its flux at the end of the last step that the flux of its velocity
    // does not give, and what the drag added to it on the boundary faces,
    // read on a restart and zero at a fresh start
    auto readOrZero = [&]
    (
        const word& name,
        const word& node,
        PtrList<surfaceScalarField>& fields,
        const label nodei
    )
    {
        IOobject io
        (
            IOobject::groupName(name, node),
            mesh.time().timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        );

        if (io.typeHeaderOk<surfaceScalarField>(true))
        {
            fields.set(nodei, new surfaceScalarField(io, mesh));
        }
        else
        {
            fields.set
            (
                nodei,
                new surfaceScalarField
                (
                    IOobject
                    (
                        io.name(),
                        mesh.time().timeName(),
                        mesh,
                        IOobject::NO_READ,
                        IOobject::AUTO_WRITE
                    ),
                    mesh,
                    dimensionedScalar(dimVolume/dimTime, Zero)
                )
            );

            fields[nodei].setOriented(true);
        }
    };

    forAll(UTs_, nodei)
    {
        const word node
        (
            IOobject::groupName(bubbles_.name(), Foam::name(nodei))
        );

        phiLastOwns_.set
        (
            nodei,
            new surfaceScalarField
            (
                IOobject::groupName("phiLastOwn", node),
                fvc::flux(bubbles_.U(nodei))
            )
        );

        phiLastNeis_.set
        (
            nodei,
            new surfaceScalarField
            (
                IOobject::groupName("phiLastNei", node),
                fvc::flux(bubbles_.U(nodei))
            )
        );

        readOrZero("phiOldOwn", node, phiOldOwns_, nodei);
        readOrZero("phiOldNei", node, phiOldNeis_, nodei);
        readOrZero("phiDragOldOwn", node, phiDragOldOwns_, nodei);

        UTs_.set
        (
            nodei,
            new volVectorField
            (
                IOobject
                (
                    IOobject::groupName("UT", node),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    false
                ),
                bubbles_.U(nodei)
            )
        );
    }

    // The share of the heating by the work of the pressure every node
    // keeps through the exchanges of a step, as the last step left it: one
    // at a fresh start, the first step taking the work as adiabatic
    forAll(pressureWorkShares_, nodei)
    {
        pressureWorkShares_.set
        (
            nodei,
            new volScalarField
            (
                IOobject
                (
                    IOobject::groupName
                    (
                        "pressureWorkShare",
                        IOobject::groupName(bubbles_.name(), Foam::name(nodei))
                    ),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar(dimless, 1)
            )
        );
    }

    // The volume deficit, on a restart from the mass of the liquid read;
    // zero at a fresh start, where the mass of the liquid is its fraction
    // times its density
    correctVolumeDeficit();
}


// * * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * //

Foam::scalar Foam::bubbleSystem::realizableDeltaTFactor() const
{
    return
        realizableDeltaTFactorSet_
      ? realizableDeltaTFactor_
      : bubbles_.realizableDeltaTFactor();
}


void Foam::bubbleSystem::prepareStep()
{
    continuousPhase& liquid = liquid_;
    dispersedPhase& bubbles = bubbles_;
    const label nNodes = nNodes_;

    // The velocity of the liquid on the patches whose flux it fixes, the
    // data of the step, at the time of the step and from the cells of the
    // step before, its old time stored first: every term of the step takes
    // the value of that time, the flux of the first corrector through
    // those patches among them. A mixed condition takes a value only where
    // it is evaluated, which the correctors do at their end. The patches
    // the pressure assigns take their values from the correctors.
    {
        volVectorField::Boundary& ULb = liquid.U().boundaryFieldRef();

        forAll(ULb, patchi)
        {
            if (liquid.fixesFlux(patchi))
            {
                ULb[patchi].evaluate();
            }
        }
    }

    // The state the first corrector starts from: the bubbles transported
    // on the fluxes their nodes had at the end of the step before, the
    // ones its pressure balanced, and the liquid on its flux. On each
    // side of every face the flux of a node is the flux of its velocity
    // plus the part of its last flux that the flux of its velocity does
    // not give (phiOld). The nodes are those of the start of the step:
    // where the inversion ranks a cell anew each takes the velocity of the
    // node nearest to it in size, and its face history follows it.
    coefficients_.correctClosureShare();
    correctSingleShare();
    bubbles.prepareFluxes(bubbles.Us(), true);
    bubbles.matchFaceHistories(phiOldOwns_, true);
    bubbles.matchFaceHistories(phiOldNeis_, false);
    bubbles.matchFaceHistories(phiDragOldOwns_, true);

    // The bubble pressure in the fluxes of the end of the step before,
    // which the transport of the start of this step carries, following
    // the nodes as their face histories do
    if (transportedPbOwns_.size() == nNodes)
    {
        bubbles.matchFaceHistories(transportedPbOwns_, true);
        bubbles.matchFaceHistories(transportedPbNeis_, false);
    }

    // The share of the work of the pressure every node kept through the
    // exchanges of the step before, matched to the nodes as their
    // velocities are
    bubbles.matchNodeFields(pressureWorkShares_);

    {
        PtrList<surfaceScalarField> phiOwns(nNodes);
        PtrList<surfaceScalarField> phiNeis(nNodes);

        forAll(phiOwns, nodei)
        {
            phiOwns.set
            (
                nodei,
                zeroFaceField("phiStartOwn", nodei, dimVolume/dimTime)
            );
            phiNeis.set
            (
                nodei,
                zeroFaceField("phiStartNei", nodei, dimVolume/dimTime)
            );

            bubbles.sideFluxes
            (
                nodei,
                bubbles.U(nodei),
                phiOwns[nodei],
                phiNeis[nodei]
            );

            phiOwns[nodei] += phiOldOwns_[nodei];
            phiNeis[nodei] += phiOldNeis_[nodei];

            singleFluxBlend(nodei, phiOwns[nodei], phiNeis[nodei]);
        }

        bubbles.setNodeFaceFluxes(phiOwns, phiNeis);

        if (implicitBubblePressure() && transportedPbOwns_.size() == nNodes)
        {
            transportedOwns_.setSize(nNodes);
            transportedNeis_.setSize(nNodes);

            forAll(phiOwns, nodei)
            {
                transportedOwns_.set
                (
                    nodei,
                    new surfaceScalarField(phiOwns[nodei])
                );
                transportedNeis_.set
                (
                    nodei,
                    new surfaceScalarField(phiNeis[nodei])
                );
            }
        }
    }

    // No cell loses more of a node than it holds
    bubbles.limitFluxes();

    // The bubbles transported from the start of the step, their velocity
    // made one for all sizes where the gas is the phase itself
    // (flattenVelocities), the liquid's fraction what they leave, and its
    // mass from the start of the step on the flux the end of the step
    // before left on every face, with the fraction and the mass of the
    // side it leaves (setAlpha rebuilds the fluxes of the liquid)
    bubbles.advect();
    bubbles.flattenVelocities(singleShare_);
    liquid.setAlpha(bubbles);
    liquid.transportMass();

    // The velocities of the nodes after transport, which carried their
    // advection: their inertia, of the gas and of its virtual mass, is
    // taken on the change of velocity from these, for the whole step
    forAll(UTs_, nodei)
    {
        UTs_[nodei] = bubbles.UT(nodei);
    }

    // The mixture density of the start of the step, against which the
    // reference velocities of the nodes and of the liquid below their
    // residual fractions take their forces, then those velocities
    rho_ = liquid.alphaRho() + bubbles*bubbles.rho();
    rho_.correctBoundaryConditions();

    resolveVelocities();
    resolveLiquidVelocity();
}


void Foam::bubbleSystem::correctCoefficients()
{
    coefficients_.correct();
}


void Foam::bubbleSystem::liquidMomentum()
{
    // The momentum equation of the liquid, with the drag of every node
    // towards its velocity and the virtual mass of every node towards its
    // acceleration
    const fvMesh& mesh = mesh_;
    const Time& runTime = mesh.time();
    continuousPhase& liquid = liquid_;
    const dispersedPhase& bubbles = bubbles_;

    Info<< "Constructing momentum equation of " << liquid.name() << endl;

    volVectorField& UL = liquid.U();
    const surfaceScalarField& phiL = liquid.phi();
    const volScalarField& rhoL = liquid.rho();

    // The continuity error of the liquid's fraction at its density, for
    // the compressibility of the pressure equation, updated by every
    // corrector
    contErrLPtr_.reset
    (
        new volScalarField
        (
            "contErrL",
            fvc::ddt(liquid, rhoL) + fvc::div(liquid.alphaRhoPhi())
        )
    );

    // What the nodes exert on the liquid through the velocities and the
    // accelerations of the present iteration
    volVectorField nodeForces
    (
        IOobject("nodeForces", runTime.timeName(), mesh),
        mesh,
        dimensionedVector(dimDensity*dimAcceleration, Zero)
    );

    // Of these the drag, kept for the flux of the liquid (solvePressure)
    nodeDragPtr_.reset
    (
        new volVectorField
        (
            IOobject("nodeDrag", runTime.timeName(), mesh),
            mesh,
            dimensionedVector(nodeForces.dimensions(), Zero)
        )
    );
    volVectorField& nodeDrag = nodeDragPtr_();

    // The acceleration of a node is the change of its velocity since
    // transport, which carried its advection (nodeMomenta)
    for (label nodei = 0; nodei < nNodes_; nodei++)
    {
        const volVectorField& Ui = bubbles.U(nodei);

        nodeDrag += coefficients_.KdL(nodei)*Ui;

        nodeForces +=
            coefficients_.Vm(nodei)*(Ui - UTs_[nodei])/runTime.deltaT();
    }

    nodeForces += nodeDrag;

    // The divergence of the pseudo-turbulent stress of the liquid, M R,
    // which the wakes of the bubbles carry, explicit, on the harmonic face
    // value of the mass M as the other stresses of the liquid
    // (continuousPhase::divDevRhoReff): it vanishes on the face to a cell
    // without liquid, whose residue takes none of the stress of the cell
    // across
    const volVectorField divRPT
    (
        "divRPT",
        fvc::surfaceIntegrate
        (
            liquid.harmonicFaceValue(liquid.alphaRho())
           *(mesh.Sf() & fvc::interpolate(coefficients_.RPT()))
        )
    );

    const volScalarField& VmSum = coefficients_.VmSum();

    // The liquid in its momentum equation is its transported mass M: the
    // inertia, the drag of the nodes and the weight are on M, and so are
    // the response of its flux to the pressure and the volume flux the
    // pressure counts for it (solvePressure). The fraction derived from the
    // gas differs from M/rho by the deficit, the gas's shortfall of the
    // cell, which is not liquid. The continuity error of M against its
    // flux, zero to round-off, is taken out as in the phase equations of
    // OpenFOAM, so that the equation is M DU/Dt.
    const volScalarField& ML = liquid.alphaRho();

    ULEqnPtr_.reset
    (
        new fvVectorMatrix
        (
            fvm::ddt(ML, UL)
          + liquid.convection(UL)
          - fvm::Sp(fvc::ddt(ML) + fvc::div(liquid.alphaRhoPhi()), UL)
          + liquid.divDevRhoReff(UL)
          + divRPT
         ==
            nodeForces
          - VmSum
           *(
                fvm::ddt(UL)
              + fvm::div(phiL, UL)
              - fvm::Sp(fvc::div(phiL), UL)
            )
        )
    );

    fvVectorMatrix& ULEqn = ULEqnPtr_();

    ULEqn.relax();

    // The drag, implicit in the velocity of the liquid, is not relaxed
    ULEqn += fvm::Sp(coefficients_.KdLSum(), UL);
}


void Foam::bubbleSystem::nodeMomenta()
{
    // The momentum equation of every node of the bubbles, a predictor for
    // the pressure equation: the stress of the liquid, the drag, the
    // virtual mass, the lift and the wall lubrication in the cells; the
    // pressure gradient, the buoyancy, the dispersion, the fluid-mediated
    // stress and the bubble pressure as face terms of its flux
    // (solvePressure). The drag is linearised about the slip of the
    // iteration with its tangent Kt: Kd (U_L - U) at the velocity of the
    // iteration, Kt times the change of the velocity from it. The equation
    // has no off-diagonal terms.
    //
    // The transport carried the advection of the node, so its inertia, of
    // the gas and of the virtual mass, is taken on the change of its
    // velocity since the transport. Taken from the velocity at the start of
    // the step, the acceleration would compare nodes that are not the same
    // bubbles where the inversion sorts bubbles of different sizes into
    // other nodes.
    const fvMesh& mesh = mesh_;
    const Time& runTime = mesh.time();
    const continuousPhase& liquid = liquid_;
    dispersedPhase& bubbles = bubbles_;

    Info<< "Constructing node momentum equations of " << bubbles.name()
        << endl;

    const volVectorField& UL = liquid.U();
    const surfaceScalarField& phiL = liquid.phi();

    // The divergence of the stress of the liquid per unit volume of
    // liquid, with its sign (continuousPhase::divTau)
    const volVectorField divTauL(liquid.divTau());

    const volVectorField DDtUL
    (
        fvc::ddt(UL) + fvc::div(phiL, UL) - fvc::div(phiL)*UL
    );

    const dimensionedScalar deltaT(runTime.deltaT());

    // A node is dispersed down the gradient of the volume fraction of all
    // the bubbles, which crowd it whatever their size, with the
    // coefficient of its own class
    snGradAlphaPtr_.reset
    (
        new surfaceScalarField
        (
            "snGradAlpha",
            fvc::snGrad(bubbles)*mesh.magSf()
        )
    );

    const surfaceScalarField& snGradAlpha = snGradAlphaPtr_();

    // The fluid-mediated stress of the bubbles, P = G(alpha_G) S: every
    // node takes -(alpha_i/alpha_G) div(P) per unit volume, the acceleration
    // -(1/(rho_e alpha_p)) div(P) of a bubble in the kinetic equation
    // (rho_e = rho_G + C_vm rho_L, alpha_p the local fraction), and the
    // liquid the reaction. The divergence is taken by its chain rule,
    // G' S grad(alpha_G) + G grad(S), on each face with S from the side
    // holding more of the bubbles, whose wakes make the stress, and over
    // one fraction of the face for its two sides. The stress has no flux
    // through a boundary: its gradient is taken on the fraction with the
    // value of the cell on every boundary that is not coupled.
    volScalarField alphaG
    (
        IOobject("alphaStressCells", runTime.timeName(), mesh),
        mesh,
        dimensionedScalar(dimless, 0),
        zeroGradientFvPatchScalarField::typeName
    );
    alphaG.primitiveFieldRef() = bubbles.primitiveField();
    alphaG.correctBoundaryConditions();

    snGradAlphaStressPtr_.reset
    (
        new surfaceScalarField
        (
            "snGradAlphaStress",
            fvc::snGrad(alphaG)*mesh.magSf()
        )
    );

    const surfaceScalarField& snGradAlphaStress = snGradAlphaStressPtr_();

    snGradSpfpPtr_.reset
    (
        new surfaceScalarField
        (
            "snGradSpfp",
            fvc::snGrad(coefficients_.Spfp())*mesh.magSf()
        )
    );

    const surfaceScalarField& snGradSpfp = snGradSpfpPtr_();

    {
        surfaceScalarField SOwn(zeroFaceField("SOwn", 0, dimless));
        surfaceScalarField SNei(zeroFaceField("SNei", 0, dimless));
        sideValues(coefficients_.Spfp(), SOwn, SNei);

        surfaceScalarField aOwn(zeroFaceField("aOwn", 0, dimless));
        surfaceScalarField aNei(zeroFaceField("aNei", 0, dimless));
        sideValues(alphaG, aOwn, aNei);

        SpfpDensePtr_.reset
        (
            new surfaceScalarField
            (
                "SpfpDense",
                pos0(aOwn - aNei)*SOwn + neg(aOwn - aNei)*SNei
            )
        );

        // The share of the blend of the face, the smaller of its two
        // sides: the stress on a face is s (G' S grad(alpha) + G grad(S)),
        // the share not differentiated, so the coefficient of the gradient
        // of the fraction, s G' S, keeps its sign through the band of the
        // blend, and a face of a cell where the gas is the phase itself
        // carries no stress
        surfaceScalarField sOwn(zeroFaceField("sStressOwn", 0, dimless));
        surfaceScalarField sNei(zeroFaceField("sStressNei", 0, dimless));
        sideValues(coefficients_.stressShare(), sOwn, sNei);

        stressSharePtr_.reset
        (
            new surfaceScalarField("stressShare", min(sOwn, sNei))
        );

        // The fraction of the face, the mean of its two sides weighted by
        // their fractions, floored at residualAlpha: the force on a bubble
        // of a side falls as the fraction of that side over that of the
        // face, where over its own fraction a cell of few bubbles beside a
        // dense one takes the whole gradient of its neighbour
        // (stress-face-fraction)
        alphaStressPtr_.reset
        (
            new surfaceScalarField
            (
                "alphaStress",
                max
                (
                    (sqr(aOwn) + sqr(aNei))
                   /max(aOwn + aNei, bubbles.residualAlpha()),
                    bubbles.residualAlpha()
                )
            )
        );
    }

    const surfaceScalarField& SpfpDense = SpfpDensePtr_();
    const surfaceScalarField& alphaStress = alphaStressPtr_();
    const surfaceScalarField& stressShare = stressSharePtr_();

    // The bubble pressure, p_b/rho_e = alpha P = G(alpha) S: every node
    // takes -(m_i/alpha) grad(alpha P) per unit volume, m_i its inertia, of
    // the gas and of the virtual mass, the gradient by its chain rule,
    // G' S grad(alpha) + G grad(S), on each side of every face with the
    // fraction, G and G' of that side and S from the side holding more of
    // the bubbles, the fraction floored only to divide by it. As a face
    // term it moves the gas on the whole face gradient, the two-cell wave
    // included, which an acceleration of the cells reconstructed from the
    // faces does not see. It is explicit within the corrector, the step
    // bounded by its Courant number (bubblePressureCoNum)
    const bool hasBubblePressure = coefficients_.hasBubblePressure();

    // Solved implicitly, the holdup the bubble pressure acts on is that of
    // a backward-Euler step (implicitBubblePressureGradient), and every
    // face takes the smaller of the shares of the blend of its two cells,
    // so that the face between the gas above a surface and the surface
    // cell carries no bubble pressure
    const bool implicitPb = implicitBubblePressure();

    PtrList<surfaceScalarField> cDPbOwns(nNodes_);
    PtrList<surfaceScalarField> cDPbNeis(nNodes_);
    PtrList<surfaceScalarField> gsPbOwns(nNodes_);
    PtrList<surfaceScalarField> gsPbNeis(nNodes_);
    autoPtr<surfaceScalarField> shareFacePbPtr;

    autoPtr<surfaceScalarField> snGradSPbPtr;
    autoPtr<surfaceScalarField> SPbDensePtr;
    autoPtr<volScalarField> GPbByAlphaPtr;
    autoPtr<volScalarField> dGPbByAlphaPtr;

    if (hasBubblePressure)
    {
        bubblePressureSet_ = true;

        const volScalarField& SPb = coefficients_.bubblePressureS();

        snGradSPbPtr.reset
        (
            new surfaceScalarField
            (
                "snGradSPb",
                fvc::snGrad(SPb)*mesh.magSf()
            )
        );

        surfaceScalarField SOwn(zeroFaceField("SPbOwn", 0, SPb.dimensions()));
        surfaceScalarField SNei(zeroFaceField("SPbNei", 0, SPb.dimensions()));
        sideValues(SPb, SOwn, SNei);

        surfaceScalarField aOwn(zeroFaceField("aPbOwn", 0, dimless));
        surfaceScalarField aNei(zeroFaceField("aPbNei", 0, dimless));
        sideValues(bubbles, aOwn, aNei);

        SPbDensePtr.reset
        (
            new surfaceScalarField
            (
                "SPbDense",
                pos0(aOwn - aNei)*SOwn + neg(aOwn - aNei)*SNei
            )
        );

        const volScalarField alphaStar
        (
            max(bubbles, bubbles.residualAlpha())
        );

        GPbByAlphaPtr.reset
        (
            new volScalarField
            (
                "GPbByAlpha",
                coefficients_.bubblePressureG()/alphaStar
            )
        );

        dGPbByAlphaPtr.reset
        (
            new volScalarField
            (
                "dGPbByAlpha",
                coefficients_.bubblePressureDG()/alphaStar
            )
        );

        if (implicitPb || coefficients_.packingRegime())
        {
            const interfacialTransfer::bubblePressureModel& model =
                coefficients_.bubblePressureModel().model1In2();

            GPbByAlphaPtr.reset
            (
                new volScalarField("GPbByAlpha", model.G(bubbles)/alphaStar)
            );

            dGPbByAlphaPtr.reset
            (
                new volScalarField
                (
                    "dGPbByAlpha",
                    model.dGdAlpha(bubbles)/alphaStar
                )
            );

            surfaceScalarField sOwn(zeroFaceField("sharePbOwn", 0, dimless));
            surfaceScalarField sNei(zeroFaceField("sharePbNei", 0, dimless));
            sideValues(coefficients_.bubblePressureShare(), sOwn, sNei);

            shareFacePbPtr.reset
            (
                new surfaceScalarField("sharePbFace", min(sOwn, sNei))
            );
        }
    }

    // The drag on the flux of a node through a face. The predictor of a
    // node holds the velocity of the liquid in the cell, and the flux of
    // the predictor of a side would carry a node held to the liquid by
    // its drag through the face at the velocity of the liquid at the
    // centre of the cell of that side: half of that through the face in
    // a cell next to a wall and one and a half times it in the next,
    // where the liquid crosses the face with its flux. The drag on the
    // flux is that of the cell plus its tangent times what the slip
    // through the face differs by from the slip in the cell. The
    // predictor carries the part of the node, its diagonal K_t acting on
    // the flux and (K_t - K_d) U_i being in it; the part of the liquid is
    // added, and the flux of every side takes
    //
    //     rAU_i K_t (phi_L - U_L & S_f)
    //
    // with the coefficient and the velocity of the cell of the side and
    // phi_L the flux of the liquid through the face, of the last
    // iteration as the velocity is. It vanishes where the flux of the
    // liquid is that of its velocity in the cells. On a boundary that is
    // not coupled the difference is that of the cell next to it: a patch
    // the nodes leave through takes it in their flux, and where the patch
    // sets the flux of the node the velocity of the cell next to it is
    // rebuilt with it (solvePressure). The flux of the velocity of the
    // liquid on each side is taken as that of a node is (sideFluxes).
    surfaceScalarField dphiLOwn
    (
        zeroFaceField("dphiLOwn", 0, dimVolume/dimTime)
    );
    surfaceScalarField dphiLNei
    (
        zeroFaceField("dphiLNei", 0, dimVolume/dimTime)
    );

    bubbles.sideFluxes(0, UL, dphiLOwn, dphiLNei);

    dphiLOwn = liquid.phiOwn() - dphiLOwn;
    dphiLNei = liquid.phiNei() - dphiLNei;

    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& patch = mesh.boundary()[patchi];

        if (!patch.coupled() && !isA<wedgeFvPatch>(patch))
        {
            dphiLOwn.boundaryFieldRef()[patchi] =
                liquid.phiOwn().boundaryField()[patchi]
              - (
                    UL.boundaryField()[patchi].patchInternalField()
                  & mesh.Sf().boundaryField()[patchi]
                );
        }
    }

    for (label nodei = 0; nodei < nNodes_; nodei++)
    {
        volVectorField& Ui = bubbles.U(nodei);
        const volScalarField& alphai = bubbles.alpha(nodei);
        const volScalarField& Kd = coefficients_.Kd(nodei);
        const volScalarField& Kt = coefficients_.Kt(nodei);
        const volScalarField& Vm = coefficients_.Vm(nodei);

        // The inertia of the node, its gas at its own density and its
        // virtual mass; and, on the row of the node alone, the inertia of
        // the residual fraction of the phase where the node holds less,
        // which relaxes it to the velocity its transport gave it, as the
        // floor of the liquid's inertia relaxes the liquid to its
        // reference. A node absent from a cell of gas has no inertia and
        // no drag there, the drag of the drops on it being on their
        // unfloored mass.
        const volScalarField inertiai(alphai*bubbles.rho(nodei) + Vm);

        const volScalarField inertiaFloor
        (
            max(bubbles.residualAlpha() - alphai, scalar(0))
           *bubbles.rho(nodei)
        );

        fvVectorMatrix UiEqn
        (
            fvm::Sp((inertiai + inertiaFloor)/deltaT, Ui)
          - (inertiai + inertiaFloor)*UTs_[nodei]/deltaT
         ==
            // The stress of the liquid acts on a node where it is a bubble
            // dispersed in the liquid; where the gas is the phase itself
            // (singleShare_) the liquid is drops in it, and the gas carries
            // no stress of the liquid's
            (1 - singleShare_)*alphai*divTauL
          + Kd*UL
          + (Kt - Kd)*Ui
          - fvm::Sp(Kt, Ui)
          + Vm*DDtUL
          + coefficients_.F(nodei)
        );

        UiEqn.relax();

        const word node
        (
            IOobject::groupName(bubbles.name(), Foam::name(nodei))
        );

        rAUs_.set
        (
            nodei,
            new volScalarField
            (
                IOobject::groupName("rAU", node),
                1.0/UiEqn.A()
            )
        );

        HbyAs_.set
        (
            nodei,
            new volVectorField
            (
                IOobject::groupName("HbyA", node),
                constrainHbyA(rAUs_[nodei]*UiEqn.H(), Ui, p_rgh_)
            )
        );

        // What the drag adds to the flux of the predictor on each side
        {
            volScalarField cDrag("cDrag", rAUs_[nodei]*Kt);
            cDrag.correctBoundaryConditions();

            surfaceScalarField cOwn(zeroFaceField("cOwn", nodei, dimless));
            surfaceScalarField cNei(zeroFaceField("cNei", nodei, dimless));
            sideValues(cDrag, cOwn, cNei);

            phiDragOwns_.set
            (
                nodei,
                new surfaceScalarField
                (
                    IOobject::groupName("phiDragOwn", node),
                    cOwn*dphiLOwn
                )
            );
            phiDragNeis_.set
            (
                nodei,
                new surfaceScalarField
                (
                    IOobject::groupName("phiDragNei", node),
                    cNei*dphiLNei
                )
            );

            onInternalFaces(phiDragNeis_[nodei]);
        }

        // The response of the node to the pressure and its dispersion on
        // each side of every face: the values of the cell of that side,
        // as the kinetic flux of that side is built from them
        alpharAUfOwns_.set
        (
            nodei,
            zeroFaceField("alpharAUfOwn", nodei, dimless)
        );
        alpharAUfNeis_.set
        (
            nodei,
            zeroFaceField("alpharAUfNei", nodei, dimless)
        );

        sideValues
        (
            volScalarField(alphai*rAUs_[nodei]),
            alpharAUfOwns_[nodei],
            alpharAUfNeis_[nodei]
        );

        phiFOwns_.set(nodei, zeroFaceField("phiFOwn", nodei, dimless));
        phiFNeis_.set(nodei, zeroFaceField("phiFNei", nodei, dimless));

        sideValues
        (
            volScalarField(rAUs_[nodei]*coefficients_.D(nodei)),
            phiFOwns_[nodei],
            phiFNeis_[nodei]
        );

        phiFOwns_[nodei] *= snGradAlpha;
        phiFNeis_[nodei] *= snGradAlpha;

        // The fluid-mediated stress on each side: the share of the blend
        // of the face times the side's own fraction of the node over that
        // of the face, times G' on the gradient of the fraction, with S
        // from the denser side, and times G on the gradient of S
        {
            surfaceScalarField cOwn(zeroFaceField("cOwn", nodei, dimless));
            surfaceScalarField cNei(zeroFaceField("cNei", nodei, dimless));

            sideValues
            (
                volScalarField
                (
                    rAUs_[nodei]*alphai*coefficients_.dGAlpha()
                ),
                cOwn,
                cNei
            );

            cOwn *= stressShare/alphaStress;
            cNei *= stressShare/alphaStress;

            phiFOwns_[nodei] += cOwn*SpfpDense*snGradAlphaStress;
            phiFNeis_[nodei] += cNei*SpfpDense*snGradAlphaStress;

            sideValues
            (
                volScalarField
                (
                    rAUs_[nodei]*alphai*coefficients_.GAlpha()
                ),
                cOwn,
                cNei
            );

            cOwn *= stressShare/alphaStress;
            cNei *= stressShare/alphaStress;

            phiFOwns_[nodei] += cOwn*snGradSpfp;
            phiFNeis_[nodei] += cNei*snGradSpfp;
        }

        // The bubble pressure on each side, on the mobility of the node
        // times its inertia, nil on every boundary that is not coupled: a
        // cell next to a wall, an inlet or an outlet takes the gradient of
        // its inner faces, an inlet of gas alone being no swarm that pushes
        // the bubbles of the cell
        if (hasBubblePressure)
        {
            const volScalarField mobilityMass(rAUs_[nodei]*inertiai);

            cDPbOwns.set(nodei, zeroFaceField("cPbOwn", nodei, dimTime));
            cDPbNeis.set(nodei, zeroFaceField("cPbNei", nodei, dimTime));

            sideValues
            (
                volScalarField(mobilityMass*dGPbByAlphaPtr()),
                cDPbOwns[nodei],
                cDPbNeis[nodei]
            );

            surfaceScalarField cOwn(zeroFaceField("cGPbOwn", nodei, dimTime));
            surfaceScalarField cNei(zeroFaceField("cGPbNei", nodei, dimTime));

            sideValues
            (
                volScalarField(mobilityMass*GPbByAlphaPtr()),
                cOwn,
                cNei
            );

            if (shareFacePbPtr.valid())
            {
                cDPbOwns[nodei] *= shareFacePbPtr();
                cDPbNeis[nodei] *= shareFacePbPtr();
                cOwn *= shareFacePbPtr();
                cNei *= shareFacePbPtr();
            }

            gsPbOwns.set
            (
                nodei,
                new surfaceScalarField("gsPbOwn", cOwn*snGradSPbPtr())
            );
            gsPbNeis.set
            (
                nodei,
                new surfaceScalarField("gsPbNei", cNei*snGradSPbPtr())
            );

            forAll(mesh.boundary(), patchi)
            {
                if (!mesh.boundary()[patchi].coupled())
                {
                    cDPbOwns[nodei].boundaryFieldRef()[patchi] = Zero;
                    cDPbNeis[nodei].boundaryFieldRef()[patchi] = Zero;
                    gsPbOwns[nodei].boundaryFieldRef()[patchi] = Zero;
                    gsPbNeis[nodei].boundaryFieldRef()[patchi] = Zero;
                }
            }
        }
    }

    // The bubble pressure on each side, on the gradient of the holdup of
    // the latest transport, or of the holdup solved implicitly
    if (hasBubblePressure)
    {
        tmp<surfaceScalarField> tsnGradAlphaPb;

        if (implicitPb)
        {
            tsnGradAlphaPb =
                implicitBubblePressureGradient
                (
                    cDPbOwns,
                    cDPbNeis,
                    SPbDensePtr()
                );

            pbOwns_.setSize(nNodes_);
            pbNeis_.setSize(nNodes_);
        }
        else if (nonOrthogonalCorrectionNil(mesh))
        {
            tsnGradAlphaPb = tmp<surfaceScalarField>(snGradAlpha);
        }
        else
        {
            // On a mesh that is not orthogonal, the gradient with its
            // correction limited, which makes no extremum and takes no
            // boundary value of the holdup into the gradient of the cells
            tsnGradAlphaPb =
                limitedFaceGradient
                (
                    bubbles,
                    bubblePressureCoefficient
                    (
                        cDPbOwns,
                        cDPbNeis,
                        SPbDensePtr()
                    )
                );
        }

        const surfaceScalarField& snGradAlphaPb = tsnGradAlphaPb();

        for (label nodei = 0; nodei < nNodes_; nodei++)
        {
            const surfaceScalarField pbOwn
            (
                cDPbOwns[nodei]*SPbDensePtr()*snGradAlphaPb + gsPbOwns[nodei]
            );
            const surfaceScalarField pbNei
            (
                cDPbNeis[nodei]*SPbDensePtr()*snGradAlphaPb + gsPbNeis[nodei]
            );

            phiFOwns_[nodei] += pbOwn;
            phiFNeis_[nodei] += pbNei;

            if (implicitPb)
            {
                pbOwns_.set(nodei, new surfaceScalarField(pbOwn));
                pbNeis_.set(nodei, new surfaceScalarField(pbNei));
            }
        }
    }

    // The inertia of the mixture against a change of its velocity within
    // the step, per unit volume: the diagonal of the equation of the
    // liquid, with the inertia of residualAlpha where it runs out, and of
    // every node
    inertiaPtr_.reset
    (
        new volScalarField
        (
            "inertia",
            ULEqnPtr_().A()
          + max(liquid.residualAlpha() - liquid.alphaFromMass(), scalar(0))
           *liquid.rho()/deltaT
        )
    );

    for (label nodei = 0; nodei < nNodes_; nodei++)
    {
        inertiaPtr_() += 1.0/rAUs_[nodei];
    }
}


void Foam::bubbleSystem::solvePressure(pimpleControl& pimple)
{
    // One corrector of the pressure equation of the mixture: the volume
    // fluxes of the liquid and of every node of the bubbles, each answering
    // the pressure through its own momentum equation, conserve the volume
    // together but for the compressibility of each phase. Every phase is
    // treated as one of a multifluid model: its volume flux on a face is
    // its face fraction times its flux, the flux of its predictor plus the
    // face terms, and its response to the pressure. Once the pressure is
    // solved the flux of every node is corrected by its own response and
    // the moments are transported again from the start of the step on
    // those fluxes. Where the liquid runs out the equation is that of the
    // gas, which keeps it well posed.
    const fvMesh& mesh = mesh_;
    const Time& runTime = mesh.time();
    continuousPhase& liquid = liquid_;
    dispersedPhase& bubbles = bubbles_;
    const label nNodes = nNodes_;
    volScalarField& p = p_;
    volScalarField& p_rgh = p_rgh_;
    volScalarField& rho = rho_;
    surfaceScalarField& phiMix = phiMix_;
    const uniformDimensionedVectorField& g = g_;
    const volScalarField& gh = gh_;
    const surfaceScalarField& ghf = ghf_;
    const fvVectorMatrix& ULEqn = ULEqnPtr_();
    volScalarField& contErrL = contErrLPtr_();

    volVectorField& UL = liquid.U();
    const volScalarField& rhoL = liquid.rho();

    const volScalarField& psiL = liquid.thermo().psi();
    const volScalarField& psiG = bubbles.thermo().psi();
    const volScalarField& rhoG = bubbles.rho();

    // The fraction of the liquid from its transported mass, on which its
    // inertia is floored at residualAlpha and its presence on the faces is
    // read
    const volScalarField alphaLiquid(liquid.alphaFromMass());

    const volScalarField rAUL
    (
        IOobject::groupName("rAU", liquid.name()),
        1.0
       /(
            ULEqn.A()
          + max(liquid.residualAlpha() - alphaLiquid, scalar(0))
           *rhoL/runTime.deltaT()
        )
    );

    // The response of the liquid to the pressure on the faces, on its
    // volume fraction and not on the fraction floored at residualAlpha: the
    // cell equation of the liquid is weighted by its fraction with its
    // inertia floored, so a liquid below its residual fraction keeps the
    // velocity it has, and on the faces its response and its buoyancy
    // vanish with it. On the floored fraction it has the response of a full
    // liquid without its drag and its own buoyancy, and falls freely.
    surfaceScalarField alpharAUfL(fvc::interpolate(alphaLiquid*rAUL));

    // Where the velocity of the liquid is given on a boundary its flux is
    // too, and the pressure does not change it: the response of the liquid
    // on such a boundary is zero, and its flux there is the flux of the
    // boundary velocity of the step (below). On a boundary of given
    // pressure, as the surface of a column the bubbles leave through and
    // the liquid does not, the pressure equation would otherwise let the
    // liquid out in the equation and keep it in the flux.
    forAll(mesh.boundary(), patchi)
    {
        if (liquid.fixesFlux(patchi))
        {
            alpharAUfL.boundaryFieldRef()[patchi] = Zero;
        }
    }

    // What the nodes exert on the liquid besides their drag and virtual
    // mass, as a flux, so that it is balanced on the faces the pressure
    // acts on: the dispersion, every node going down the gradient of the
    // volume fraction of all the bubbles and pushing the liquid up it, the
    // reaction of the fluid-mediated stress of the bubbles, the whole of
    // what the nodes take, and the opposite of the explicit forces on the
    // nodes. The reaction of a force on the nodes of a cell acts on the
    // liquid of that cell: every term takes the response of the liquid
    // from the side that holds it, by its presence, as its other face
    // terms do. Interpolated linearly, the face of a surface would give
    // the liquid above it half the reaction of the forces on the bubbles
    // below, on the floored response of that liquid.
    const surfaceScalarField& snGradAlpha = snGradAlphaPtr_();
    const surfaceScalarField liquidShare(liquidPresenceShare());

    // The response of the liquid on the fraction of all the bubbles, whose
    // stress it takes back over the fraction of the face, as the nodes
    const volScalarField rAULAlphaG(rAUL*bubbles);
    const surfaceScalarField& alphaStress = alphaStressPtr_();

    surfaceScalarField phiFL
    (
        IOobject("phiF", runTime.timeName(), mesh),
        mesh,
        dimensionedScalar(dimVolume/dimTime, 0)
    );

    for (label nodei = 0; nodei < nNodes; nodei++)
    {
        phiFL -=
            presenceInterpolate
            (
                volScalarField(rAUL*coefficients_.D(nodei)), liquidShare
            )
           *snGradAlpha;
    }

    phiFL -=
        (
            presenceInterpolate
            (
                volScalarField(rAULAlphaG*coefficients_.dGAlpha()), liquidShare
            )
           *SpfpDensePtr_()*snGradAlphaStressPtr_()
          + presenceInterpolate
            (
                volScalarField(rAULAlphaG*coefficients_.GAlpha()), liquidShare
            )
           *snGradSpfpPtr_()
        )
       *stressSharePtr_()/alphaStress;

    phiFL +=
        presenceInterpolate
        (
            volVectorField(rAUL*coefficients_.FSum()), liquidShare
        )
      & mesh.Sf();

    // Update the densities and the pressure from p_rgh (the coupled
    // patches exchanged: the two sides of a processor face must build the
    // face from the same values)
    rho = liquid.alphaRho() + bubbles*rhoG;
    rho.correctBoundaryConditions();
    p_rgh = p - rho*gh;
    p_rgh.boundaryFieldRef().evaluateCoupled<void>(UPstream::defaultCommsType);

    volVectorField HbyAL(IOobject::groupName("HbyA", liquid.name()), UL);

    // The reference velocity of the liquid below its residual fraction
    // (resolveLiquidVelocity)
    HbyAL =
        rAUL
       *(
            ULEqn.H()
          + max(liquid.residualAlpha() - alphaLiquid, scalar(0))
           *rhoL*ULResolvedPtr_()/runTime.deltaT()
        );

    const surfaceScalarField ghSnGradRho
    (
        "ghSnGradRho",
        ghf*fvc::snGrad(rho)*mesh.magSf()
    );

    // Buoyancy: what is left of the gravity on the liquid once the
    // hydrostatic pressure of the mixture is taken out, its slip against
    // the bubbles, on the fraction and the density of the bubbles of the
    // side that holds the liquid, weighted by its presence on the two
    // sides, as the transport of the liquid carries the fraction there. A
    // surface at rest then keeps the water and the gas each at rest under
    // its own hydrostatics, the jump of p_rgh across the face the
    // hydrostatic one; interpolated linearly, the face gives each phase a
    // slip buoyancy on half the other, a counter-current exchange that the
    // transports refuse.

    // The dynamic part of the pressure drop across a face, what is left of
    // it once the hydrostatic drop of the mixture is taken out, is shared
    // between the two half-cells of the face in proportion to their
    // inertia, the sum of the diagonals of the momentum equations of the
    // phases in each: a face moves at one velocity, and the drop across
    // each half accelerates that half at it. Between like cells each half
    // takes the drop of the face; across the face of a surface the water
    // half takes nearly the whole drop and the gas half next to none, the
    // kink the pressure of a sharp interface has.
    surfaceScalarField inertiaOwn
    (
        IOobject("inertiaOwn", runTime.timeName(), mesh),
        mesh,
        dimensionedScalar(inertiaPtr_().dimensions(), Zero)
    );
    surfaceScalarField inertiaNei(inertiaOwn);

    sideValues(inertiaPtr_(), inertiaOwn, inertiaNei);

    const surfaceScalarField inertiaFace(0.5*(inertiaOwn + inertiaNei));

    const surfaceScalarField dropShareOwn
    (
        "dropShareOwn", inertiaOwn/inertiaFace
    );
    const surfaceScalarField dropShareNei
    (
        "dropShareNei", inertiaNei/inertiaFace
    );

    // The liquid, one flux per face, takes the share of the side that
    // holds it, by its presence
    const surfaceScalarField dropShareL
    (
        "dropShareL",
        presenceInterpolate(inertiaPtr_(), liquidShare)/inertiaFace
    );

    // The response of the flux of the liquid to the dynamic drop
    const surfaceScalarField responseL("responseL", alpharAUfL*dropShareL);

    const surfaceScalarField phigL
    (
        alpharAUfL
       *(
            dropShareL*ghSnGradRho
          - presenceInterpolate
            (
                volScalarField(bubbles*(rhoL - rhoG)),
                liquidShare
            )
           *(g & mesh.Sf())
        )
    );

    // The inertia on the faces (ddtCorr): the equations carry the
    // velocities of the start of the step in their cells, and the flux of a
    // phase takes them from its face flux of the start of the step, the
    // part of that flux the interpolation of the velocity does not give
    // times the coefficient of the inertia, rAU (alpha rho + Vm)/dt, nil on
    // the boundary that is not coupled. Without it the coupling of the
    // fluxes with the pressure depends on the time step.
    //
    // On a boundary whose pressure gradient is set for the flux of the
    // mixture (fixedFluxPressure: a wall, a sparger, a surface the gas
    // leaves through and the liquid does not) the flux of a node is the
    // one its patch sets: neither a correction nor a response to the
    // pressure reaches it.
    surfaceScalarField ddtCorrL
    (
        "ddtCorrL",
        fvc::interpolate
        (
            rAUL
           *(liquid.alphaRho().oldTime() + coefficients_.VmSum())
           /runTime.deltaT()
        )
       *(
            liquid.phi().oldTime()
          - (presenceInterpolate(UL.oldTime(), liquidShare) & mesh.Sf())
        )
    );

    onInternalFaces(ddtCorrL);

    // The drag of the nodes on the flux of the liquid. The predictor holds
    // the drag at the velocities U_i of the nodes in the cells; the flux
    // takes it at the fluxes phi_i of the nodes through the face, so the
    // difference is added, on each side with the coefficient of its cell:
    //
    //     rAU_L sum_i K_i (phi_i - U_i & S_f)
    //
    // U_i are the velocities in the momentum equation of the liquid.
    // Without this term the liquid loses part of its momentum at every
    // step.
    volVectorField nodeDragL("nodeDragL", rAUL*nodeDragPtr_());
    nodeDragL.correctBoundaryConditions();

    surfaceScalarField phiDragL
    (
        "phiDragL",
      - (presenceInterpolate(nodeDragL, liquidShare) & mesh.Sf())
    );

    for (label nodei = 0; nodei < nNodes; nodei++)
    {
        volScalarField cDrag("cDrag", rAUL*coefficients_.KdL(nodei));
        cDrag.correctBoundaryConditions();

        surfaceScalarField cOwn(zeroFaceField("cOwnL", nodei, dimless));
        surfaceScalarField cNei(zeroFaceField("cNeiL", nodei, dimless));
        sideValues(cDrag, cOwn, cNei);

        phiDragL +=
            liquidShare*cOwn*bubbles.phiOwn(nodei)
          + (1 - liquidShare)*cNei*bubbles.phiNei(nodei);
    }

    onInternalFaces(phiDragL);

    // The velocity of the liquid on a face, of its predictor and of the
    // old time alike, from the side that holds the liquid, by its presence,
    // as its buoyancy is: interpolated linearly, the face of a surface
    // takes half the velocity of the mist above it as the water's and
    // carries water up through the face.
    surfaceScalarField phiHbyAL
    (
        IOobject::groupName("phiHbyA", liquid.name()),
        (presenceInterpolate(HbyAL, liquidShare) & mesh.Sf())
      + ddtCorrL + phiDragL - phiFL - phigL
    );

    // On a boundary whose flux the velocity of the liquid fixes, the flux of
    // its boundary velocity, as the condition gives it at this corrector
    forAll(mesh.boundary(), patchi)
    {
        if (liquid.fixesFlux(patchi))
        {
            phiHbyAL.boundaryFieldRef()[patchi] =
                UL.boundaryField()[patchi] & mesh.Sf().boundaryField()[patchi];
        }
    }

    // The share of the cells where the bubbles are the phase itself, on
    // the fractions of this corrector
    correctSingleShare();

    // The side of the liquid that flows out at the flux given: the
    // owner's where the flux points out of the owner, the neighbour's
    // where it points out of the neighbour, and half of each where it is
    // zero, the one flux of the face having one slope
    auto liquidSides = [&]
    (
        const surfaceScalarField& phiOwn,
        const surfaceScalarField& phiNei,
        surfaceScalarField& bOwn,
        surfaceScalarField& bNei
    )
    {
        auto sides = []
        (
            const scalar pOwn,
            const scalar pNei,
            scalar& o,
            scalar& n
        )
        {
            const bool outOwn = pOwn > 0;
            const bool outNei = pNei < 0;
            const bool neither = !outOwn && !outNei;
            const bool zeroOwn = neither && pOwn == 0;
            const bool zeroNei = neither && pNei == 0;
            const scalar both = (zeroOwn && zeroNei) ? 0.5 : 1;
            o = outOwn ? 1 : (zeroOwn ? both : 0);
            n = outNei ? 1 : (zeroNei ? both : 0);
        };

        forAll(bOwn, facei)
        {
            sides(phiOwn[facei], phiNei[facei], bOwn[facei], bNei[facei]);
        }

        forAll(bOwn.boundaryField(), patchi)
        {
            scalarField& bOwnp = bOwn.boundaryFieldRef()[patchi];
            scalarField& bNeip = bNei.boundaryFieldRef()[patchi];
            const scalarField& pOwnp = phiOwn.boundaryField()[patchi];
            const scalarField& pNeip = phiNei.boundaryField()[patchi];
            forAll(bOwnp, facei)
            {
                sides(pOwnp[facei], pNeip[facei], bOwnp[facei], bNeip[facei]);
            }
        }

        bOwn.setOriented(false);
        bNei.setOriented(false);
    };

    // What the drag adds to the flux of the predictor of every node on
    // each side (nodeMomenta). Where the bubbles are the phase itself the
    // predictors of the nodes take one velocity, their mean by the volume
    // fractions (below), and so does what the drag adds to them, by the
    // fractions of the side
    PtrList<surfaceScalarField> phiDragOwns(nNodes);
    PtrList<surfaceScalarField> phiDragNeis(nNodes);

    {
        surfaceScalarField sOwn(zeroFaceField("sDragOwn", 0, dimless));
        surfaceScalarField sNei(zeroFaceField("sDragNei", 0, dimless));
        sideValues(singleShare_, sOwn, sNei);

        surfaceScalarField meanOwn
        (
            zeroFaceField("phiDragMeanOwn", 0, dimVolume/dimTime)
        );
        surfaceScalarField meanNei
        (
            zeroFaceField("phiDragMeanNei", 0, dimVolume/dimTime)
        );
        surfaceScalarField sumOwn(zeroFaceField("alphaSumOwn", 0, dimless));
        surfaceScalarField sumNei(zeroFaceField("alphaSumNei", 0, dimless));

        forAll(phiDragOwns_, nodei)
        {
            surfaceScalarField aOwn(zeroFaceField("aOwn", nodei, dimless));
            surfaceScalarField aNei(zeroFaceField("aNei", nodei, dimless));
            sideValues(bubbles.alpha(nodei), aOwn, aNei);

            meanOwn += aOwn*phiDragOwns_[nodei];
            meanNei += aNei*phiDragNeis_[nodei];
            sumOwn += aOwn;
            sumNei += aNei;
        }

        meanOwn /= max(sumOwn, bubbles.residualAlpha());
        meanNei /= max(sumNei, bubbles.residualAlpha());

        forAll(phiDragOwns_, nodei)
        {
            phiDragOwns.set
            (
                nodei,
                new surfaceScalarField
                (
                    IOobject::groupName
                    (
                        "phiDragOwn",
                        IOobject::groupName(bubbles.name(), Foam::name(nodei))
                    ),
                    (1 - sOwn)*phiDragOwns_[nodei] + sOwn*meanOwn
                )
            );
            phiDragNeis.set
            (
                nodei,
                new surfaceScalarField
                (
                    IOobject::groupName
                    (
                        "phiDragNei",
                        IOobject::groupName(bubbles.name(), Foam::name(nodei))
                    ),
                    (1 - sNei)*phiDragNeis_[nodei] + sNei*meanNei
                )
            );
        }
    }

    // The same for every node, on each side of every face: its buoyancy
    // in the liquid on the fraction of the liquid and the densities of
    // that side, its inertia on the faces, what the drag adds, and what
    // the faces add to the flux of its predictor besides the pressure,
    // the values of the cell of that side, as the kinetic flux of that
    // side is built from them. Nothing on a boundary of fixedFluxPressure
    PtrList<surfaceScalarField> dphiOtherOwns(nNodes);
    PtrList<surfaceScalarField> dphiOtherNeis(nNodes);

    forAll(dphiOtherOwns, nodei)
    {
        const volScalarField& rAUi = rAUs_[nodei];

        surfaceScalarField slipOwn
        (
            zeroFaceField("slipOwn", nodei, dimDensity)
        );
        surfaceScalarField slipNei
        (
            zeroFaceField("slipNei", nodei, dimDensity)
        );

        // The liquid's weight in the slip is its mass
        sideValues
        (
            volScalarField(liquid.alphaRho()*(1 - bubbles.rho(nodei)/rhoL)),
            slipOwn,
            slipNei
        );

        surfaceScalarField ddtCorrOwn
        (
            zeroFaceField("ddtCorrOwn", nodei, dimless)
        );
        surfaceScalarField ddtCorrNei
        (
            zeroFaceField("ddtCorrNei", nodei, dimless)
        );

        sideValues
        (
            volScalarField
            (
                rAUi
               *(
                    bubbles.alpha(nodei)*bubbles.rho(nodei)
                  + coefficients_.Vm(nodei)
                )
               /runTime.deltaT()
            ),
            ddtCorrOwn,
            ddtCorrNei
        );

        // On a boundary that is not coupled, what the drag adds to the
        // flux of the predictor of the cell next to the face plus the
        // inertia on what it added at the end of the last step, the sum
        // kept from step to step (completeStep) as the face history of a
        // face inside keeps its own. A patch the nodes leave through
        // takes it in their flux, which is that of the predictor of the
        // cell there (below), so that they leave with the flux of the
        // liquid through the patch plus their slip; where the patch sets
        // the flux of the node that flux takes none of it, and the
        // velocity of the cell next to the patch is rebuilt with it
        phiFaceOwns_.set
        (
            nodei,
            new surfaceScalarField
            (
                IOobject::groupName
                (
                    "phiFaceOwn",
                    IOobject::groupName(bubbles.name(), Foam::name(nodei))
                ),
                ddtCorrOwn*phiDragOldOwns_[nodei] + phiDragOwns[nodei]
            )
        );

        ddtCorrOwn *= phiOldOwns_[nodei];
        ddtCorrNei *= phiOldNeis_[nodei];

        ddtCorrOwn += phiDragOwns[nodei];
        ddtCorrNei += phiDragNeis[nodei];

        onInternalFaces(ddtCorrOwn);
        onInternalFaces(ddtCorrNei);

        dphiOtherOwns.set
        (
            nodei,
            new surfaceScalarField
            (
                IOobject::groupName
                (
                    "dphiOtherOwn",
                    IOobject::groupName(bubbles.name(), Foam::name(nodei))
                ),
                ddtCorrOwn
              - phiFOwns_[nodei]
              - alpharAUfOwns_[nodei]
               *(dropShareOwn*ghSnGradRho + slipOwn*(g & mesh.Sf()))
            )
        );

        dphiOtherNeis.set
        (
            nodei,
            new surfaceScalarField
            (
                IOobject::groupName
                (
                    "dphiOtherNei",
                    IOobject::groupName(bubbles.name(), Foam::name(nodei))
                ),
                ddtCorrNei
              - phiFNeis_[nodei]
              - alpharAUfNeis_[nodei]
               *(dropShareNei*ghSnGradRho + slipNei*(g & mesh.Sf()))
            )
        );

        notOnFixedFluxPressure(dphiOtherOwns[nodei]);
        notOnFixedFluxPressure(dphiOtherNeis[nodei]);

        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& patch = mesh.boundary()[patchi];

            if
            (
                !patch.coupled()
             && !isA<wedgeFvPatch>(patch)
             && bubbles.correctable(patchi)
            )
            {
                dphiOtherOwns[nodei].boundaryFieldRef()[patchi] +=
                    phiFaceOwns_[nodei].boundaryField()[patchi];
            }
        }
    }

    // Where the bubbles are the phase itself the nodes move together, as
    // one fluid: their predictors there take one velocity, the mean of the
    // nodes by their volume fractions. Each with its own, no drag and no
    // virtual mass holding it to the liquid, a node keeps the velocity its
    // bubbles rose with, and the nodes part and cross in the gas above a
    // surface, the pressure holding their sum alone.
    {
        volVectorField HbyAMean
        (
            IOobject("HbyAMean", runTime.timeName(), mesh),
            mesh,
            dimensionedVector(dimVelocity, Zero)
        );

        volScalarField alphaSum
        (
            IOobject("alphaSum", runTime.timeName(), mesh),
            mesh,
            dimensionedScalar(dimless, 0)
        );

        forAll(HbyAs_, nodei)
        {
            HbyAMean += bubbles.alpha(nodei)*HbyAs_[nodei];
            alphaSum += bubbles.alpha(nodei);
        }

        HbyAMean /= max(alphaSum, bubbles.residualAlpha());

        forAll(HbyAs_, nodei)
        {
            HbyAs_[nodei] =
                (1 - singleShare_)*HbyAs_[nodei] + singleShare_*HbyAMean;
        }
    }

    // The continuity errors of the fluxes of the last corrector, which the
    // compressibility terms below take the continuity of those fluxes
    // from: taken from an earlier flux, the difference of the two would be
    // a source. The one of the bubbles is that of their moments, to the
    // tolerance of their equations.
    contErrL = fvc::ddt(liquid, rhoL) + fvc::div(liquid.alphaRhoPhi());

    const volScalarField contErrG
    (
        fvc::ddt(bubbles, rhoG) + fvc::div(bubbles.alphaRhoPhi())
    );

    // The compressibility of the liquid and of the gas: the volume each
    // gains as its density falls, explicit on the last corrector and
    // implicit in the change of the pressure (the implicit part once the
    // boundary of the pressure is set, below)
    const volScalarField pEqnCompExplicitL
    (
        (
            contErrL
          - fvc::Sp(fvc::ddt(liquid) + fvc::div(liquid.alphaPhi()), rhoL)
        )/rhoL
    );

    const volScalarField pEqnCompExplicitG
    (
        (
            contErrG
          - fvc::Sp(fvc::ddt(bubbles) + fvc::div(bubbles.alphaPhi()), rhoG)
        )/rhoG
    );

    // The volume the work of the pressure gives the gas, where the bubbles
    // carry their enthalpy: the sources heat every node by
    // dh_i = dt (dp/dt + U_i & grad(p))/rho_i (integratePressureWork),
    // which expands it by alpha_i beta_i/(rho_i Cp_i) per unit change of p
    // (pressureWorkVolume), and the node keeps the share k_i of it that the
    // exchanges of the step before left it (pressureWorkShares_). With the
    // isothermal compressibility above, a gas no liquid cools is then
    // compressed adiabatically and one the liquid holds at its temperature
    // isothermally. The change over the step is implicit in p_rgh, the
    // head of the mixture explicit, and the change along the path explicit;
    // on the nodes the last transport left, before the fluxes are prepared
    // on the nodes of the start of the step.
    volScalarField workResponse
    (
        IOobject("workResponse", runTime.timeName(), mesh),
        mesh,
        dimensionedScalar(inv(dimPressure), 0)
    );

    volScalarField workAlongPath
    (
        IOobject("workAlongPath", runTime.timeName(), mesh),
        mesh,
        dimensionedScalar(inv(dimTime), 0)
    );

    if (bubbles.energy())
    {
        const volVectorField gradp(fvc::grad(p));

        forAll(pressureWorkShares_, nodei)
        {
            const volScalarField nodeWork
            (
                pressureWorkShares_[nodei]*bubbles.pressureWorkVolume(nodei)
            );

            workResponse += nodeWork;
            workAlongPath += nodeWork*(bubbles.U(nodei) & gradp);
        }
    }

    // The flux of every node on each side of every face, the kinetic flux:
    // the flux of the velocity of the predictor of that side plus what the
    // faces add to it, and its response to the pressure, that side's
    // alpha rAU, zero on a boundary of fixedFluxPressure. The predictors are
    // given on the nodes of the start of the step, from which the transport
    // carries the moments: where the inversion of the moments of the start
    // ranks a cell anew, each takes the predictor of the node nearest to it
    // in size.
    const PtrList<volVectorField> HbyAsStart(bubbles.prepareFluxes(HbyAs_));

    // The flux of every node on each side of every face without the
    // pressure, and its response to the dynamic drop of the face on that
    // side
    PtrList<surfaceScalarField> phiHbyAOwns(nNodes);
    PtrList<surfaceScalarField> phiHbyANeis(nNodes);
    PtrList<surfaceScalarField> responseOwns(nNodes);
    PtrList<surfaceScalarField> responseNeis(nNodes);

    forAll(phiHbyAOwns, nodei)
    {
        phiHbyAOwns.set
        (
            nodei,
            zeroFaceField("phiHbyAOwn", nodei, dimVolume/dimTime)
        );
        phiHbyANeis.set
        (
            nodei,
            zeroFaceField("phiHbyANei", nodei, dimVolume/dimTime)
        );

        bubbles.sideFluxes
        (
            nodei,
            HbyAsStart[nodei],
            phiHbyAOwns[nodei],
            phiHbyANeis[nodei]
        );

        phiHbyAOwns[nodei] += dphiOtherOwns[nodei];
        phiHbyANeis[nodei] += dphiOtherNeis[nodei];

        responseOwns.set
        (
            nodei,
            new surfaceScalarField
            (
                IOobject::groupName
                (
                    "responseOwn",
                    IOobject::groupName(bubbles.name(), Foam::name(nodei))
                ),
                alpharAUfOwns_[nodei]*dropShareOwn
            )
        );
        responseNeis.set
        (
            nodei,
            new surfaceScalarField
            (
                IOobject::groupName
                (
                    "responseNei",
                    IOobject::groupName(bubbles.name(), Foam::name(nodei))
                ),
                alpharAUfNeis_[nodei]*dropShareNei
            )
        );

        notOnFixedFluxPressure(responseOwns[nodei]);
        notOnFixedFluxPressure(responseNeis[nodei]);

        // One flux where the gas is the phase itself: the predictor flux
        // and the response of a node blended to one value on the two
        // sides there, so the flux at any gradient is one
        singleFluxBlend(nodei, phiHbyAOwns[nodei], phiHbyANeis[nodei]);
        singleFluxBlend(nodei, responseOwns[nodei], responseNeis[nodei]);
    }

    // The compressibility of the two phases, built once the boundary of
    // the pressure is set (a matrix on p_rgh updates the coefficients of
    // its boundary, which a fixedFluxPressure patch has to have been
    // given the gradient of)
    tmp<fvScalarMatrix> pEqnCompL;
    tmp<fvScalarMatrix> pEqnCompG;

    // The volume deficit of the end of the last step (deriveLiquid): the
    // volume the sources of the gas freed, the volume of the mass the
    // liquid received, what a cut flux or an overfilled cell left, which
    // the fluxes of this step bring in or take away over the step, explicit
    const volScalarField sourceVolumeRate
    (
        "sourceVolumeRate",
        volumeDeficit_/runTime.deltaT()
    );

    // The change of the volume of the gas with the pressure of the step,
    // where the phase change follows the pressure (boiling through the
    // saturation temperature, nucleation through the supersaturation),
    // implicit: explicit, the volume of a step and the pressure of the next
    // chase each other. It is taken on the change of p_rgh over the step,
    // which leaves out of the change of p that of the head of the mixture,
    // (rho - rho_old) gh
    const volScalarField volumeResponse
    (
        "volumeResponse",
        dmdtdp_/rhoG
    );

    const volScalarField p_rgh_0(p_rgh);
    const volScalarField p_0(p);

    // The level of the pressure is free, and a cell gives it, only where
    // no boundary gives the pressure and nothing in the equation answers
    // to a uniform change of it: neither phase compressible where it is
    // present, no phase change that follows the pressure and no work of
    // the pressure on the gas. Where one of these answers, it sets the
    // level, and a reference would make its cell a source of volume
    const bool levelFree =
        p_rgh.needReference()
     && gMax((liquid*psiL/rhoL)().primitiveField()) <= 0
     && gMax((bubbles*psiG/rhoG)().primitiveField()) <= 0
     && gMax(mag(volumeResponse.primitiveField())) <= 0
     && gMax(mag(workResponse.primitiveField())) <= 0;

    // The pressure counts the flux of a node through a face as the flux of
    // the moments it moves, the one the transport carries: the owner's side
    // where its flux points out of the owner, with the owner's fraction of
    // the node, the neighbour's where it points out of the neighbour, both
    // where the two streams collide, none where they part; and the one
    // flux of the liquid with the fraction of the side it leaves. These
    // fluxes are piecewise linear in the pressure, with a kink where the
    // flux of a side turns, and are balanced exactly:
    //
    // 1. the pressure is solved on the slopes of the sides that flow out at
    //    the gradient of the last corrector, m*;
    // 2. the fluxes of every side are taken at the gradient found;
    // 3. where the flux of the mixture counted on a face differs from the
    //    one the sides read at that gradient carry, the sides are counted
    //    anew and the pressure is solved again, up to nFluxSidePasses
    //    times; the user is warned where faces still differ in the last.
    //
    // At the fixed point the counted flux is the kinetic flux, and the
    // moments are transported on the fluxes the pressure balanced. On the
    // internal and the coupled faces the slope counted is that of the flux
    // the transport carries, zero where the two streams of a node part: a
    // side that turns in a pass is counted in the next.
    surfaceScalarField mStar("mStar", -fvc::snGrad(p_rgh)*mesh.magSf());

    surfaceScalarField mSfGradp
    (
        IOobject("mSfGradp", runTime.timeName(), mesh),
        mesh,
        dimensionedScalar(mStar.dimensions(), Zero)
    );

    PtrList<surfaceScalarField> phiOwns(nNodes);
    PtrList<surfaceScalarField> phiNeis(nNodes);
    PtrList<surfaceScalarField> counted(nNodes);
    PtrList<surfaceScalarField> transported(nNodes);
    surfaceScalarField phiOwnL("phiOwnL", phiHbyAL + responseL*mStar);
    surfaceScalarField phiNeiL("phiNeiL", phiHbyAL + responseL*mStar);
    surfaceScalarField bOwnL
    (
        IOobject("bOwnL", runTime.timeName(), mesh),
        mesh,
        dimensionedScalar(dimless, 0)
    );
    surfaceScalarField bNeiL
    (
        IOobject("bNeiL", runTime.timeName(), mesh),
        mesh,
        dimensionedScalar(dimless, 0)
    );
    surfaceScalarField rAUf("rAUf", responseL);
    label nUnsettled = 0;
    label nPasses = 0;

    // The fluxes of every side at m*, from which the scheme reads the
    // sides that flow out
    forAll(phiOwns, nodei)
    {
        const word node
        (
            IOobject::groupName(bubbles.name(), Foam::name(nodei))
        );

        phiOwns.set
        (
            nodei,
            new surfaceScalarField
            (
                IOobject::groupName("phiOwn", node),
                phiHbyAOwns[nodei] + responseOwns[nodei]*mStar
            )
        );

        phiNeis.set
        (
            nodei,
            new surfaceScalarField
            (
                IOobject::groupName("phiNei", node),
                phiHbyANeis[nodei] + responseNeis[nodei]*mStar
            )
        );
    }

    bubbles.setNodeFaceFluxes(phiOwns, phiNeis);
    liquid.setStreams(phiOwnL, phiNeiL);

    const label maxPasses =
        mesh_.solutionDict().subDict("PIMPLE").getOrDefault<label>
        (
            "nFluxSidePasses",
            8
        );

    for (label pass = 0; pass < maxPasses; pass++)
    {
        nPasses = pass + 1;

        // The flux of every node as counted at m*: its kinetic flux, what
        // the patches set included, and its slope on the sides that flow
        // out; and the liquid's
        PtrList<surfaceScalarField> kineticStars(nNodes);
        PtrList<surfaceScalarField> slopes(nNodes);

        forAll(kineticStars, nodei)
        {
            kineticStars.set(nodei, bubbles.nodeFlux(nodei));

            surfaceScalarField fractionOwn
            (
                zeroFaceField("countedOwn", nodei, dimless)
            );
            surfaceScalarField fractionNei
            (
                zeroFaceField("countedNei", nodei, dimless)
            );

            bubbles.countedFractions(nodei, fractionOwn, fractionNei);

            slopes.set
            (
                nodei,
                new surfaceScalarField
                (
                    IOobject::groupName
                    (
                        "slope",
                        IOobject::groupName(bubbles.name(), Foam::name(nodei))
                    ),
                    fractionOwn*responseOwns[nodei]
                  + fractionNei*responseNeis[nodei]
                )
            );
        }

        // The liquid: its counted flux at m*, with the fraction of the
        // start of the step of the side it leaves, and its slope on that
        // side with its fraction
        liquidSides(phiOwnL, phiNeiL, bOwnL, bNeiL);

        surfaceScalarField aOwnL("aOwnL", bOwnL);
        surfaceScalarField aNeiL("aNeiL", bOwnL);
        liquid.streamFractions(phiOwnL, phiNeiL, aOwnL, aNeiL);

        const surfaceScalarField kineticStarL
        (
            "kineticStarL", liquid.alphaPhi()
        );

        const surfaceScalarField slopeL
        (
            "slopeL",
            aOwnL*bOwnL*responseL + aNeiL*bNeiL*responseL
        );

        // The volume flux of the mixture without the change of the
        // pressure from m*, and the response of the mixture to it: every
        // phase's counted flux at m* less its slope times m*, and its slope
        surfaceScalarField phiHbyA("phiHbyA", kineticStarL - slopeL*mStar);
        rAUf = slopeL;

        forAll(kineticStars, nodei)
        {
            phiHbyA += kineticStars[nodei] - slopes[nodei]*mStar;
            rAUf += slopes[nodei];
        }

        // A face no phase answers on, a wall of a region of gas at rest
        // with its nodes' flux set by their patch, keeps the smallest
        // positive response, so that the flux through it, which is zero,
        // divides by it and stays zero
        rAUf = max(mag(rAUf), dimensionedScalar(rAUf.dimensions(), VSMALL));

        // The part of a force on the gas alone the mixture lets it move
        // at a fixed volume flux, for the implicit holdup of the bubble
        // pressure of the next corrector
        if (implicitBubblePressure())
        {
            gasForceSharePtr_.reset
            (
                new surfaceScalarField("gasForceShare", slopeL/rAUf)
            );
        }

        // Update the fixedFluxPressure boundary conditions to ensure flux
        // consistency: the flux of the mixture through a boundary is the
        // one of the liquid, which its velocity sets, and of the nodes,
        // which their patches set
        {
            surfaceScalarField phib("phib", kineticStarL);

            forAll(kineticStars, nodei)
            {
                phib += kineticStars[nodei];
            }

            setSnGrad<fixedFluxPressureFvPatchScalarField>
            (
                p_rgh.boundaryFieldRef(),
                (phiHbyA.boundaryField() - phib.boundaryField())
               /(mesh.magSf().boundaryField()*rAUf.boundaryField())
            );
        }

        if (!pEqnCompL.valid())
        {
            pEqnCompL =
                pEqnCompExplicitL
              + (liquid*psiL/rhoL)*correction(fvm::ddt(p_rgh));

            pEqnCompG =
                pEqnCompExplicitG
              + (bubbles*psiG/rhoG)*correction(fvm::ddt(p_rgh));
        }

        while (pimple.correctNonOrthogonal())
        {
            fvScalarMatrix pEqnIncomp
            (
                fvc::div(phiHbyA)
              - fvm::laplacian(rAUf, p_rgh)
            );

            fvScalarMatrix pEqn
            (
                pEqnCompL() + pEqnCompG() + pEqnIncomp
              + sourceVolumeRate
              + fvm::Sp(volumeResponse, p_rgh)
              - volumeResponse*p_rgh.oldTime()
            );

            // The volume the work of the pressure gives the gas, which the
            // fluxes take out of the cell
            if (bubbles.energy())
            {
                pEqn -=
                    fvm::Sp(workResponse/runTime.deltaT(), p_rgh)
                  + workResponse*(rho*gh - p.oldTime())/runTime.deltaT()
                  + workAlongPath;
            }

            // Where the level of the pressure is free, a cell gives it
            if (levelFree)
            {
                pEqn.setReference
                (
                    pRefCell_,
                    getRefCellValue(p_rgh, pRefCell_)
                );
            }

            pEqn.solve();

            if (pimple.finalNonOrthogonalIter())
            {
                mSfGradp = pEqnIncomp.flux()/rAUf;

                // The flux of the mixture the pressure balanced, written
                // with the fields
                phiMix = phiHbyA + pEqnIncomp.flux();
            }
        }

        // The flux of every phase on each side with its response to the
        // new pressure, set on the transport; the flux the pressure
        // counted for every node, against the one the transport carries
        phiOwnL = phiHbyAL + responseL*mSfGradp;
        phiNeiL = phiHbyAL + responseL*mSfGradp;
        liquid.setStreams(phiOwnL, phiNeiL);

        forAll(phiOwns, nodei)
        {
            phiOwns[nodei] = phiHbyAOwns[nodei] + responseOwns[nodei]*mSfGradp;
            phiNeis[nodei] = phiHbyANeis[nodei] + responseNeis[nodei]*mSfGradp;

            counted.set
            (
                nodei,
                new surfaceScalarField
                (
                    IOobject::groupName
                    (
                        "counted",
                        IOobject::groupName(bubbles.name(), Foam::name(nodei))
                    ),
                    kineticStars[nodei] + slopes[nodei]*(mSfGradp - mStar)
                )
            );
        }

        // The sides that flow out at the new gradient, read by the
        // scheme from the fluxes set
        bubbles.setNodeFaceFluxes(phiOwns, phiNeis);

        forAll(transported, nodei)
        {
            transported.set(nodei, bubbles.nodeFlux(nodei));
        }

        // The faces not settled: those on which the flux of the mixture
        // the pressure counted, on the sides of the pass, differs from the
        // one the transport carries, on the sides read at the gradient
        // found, by more than the flux the round-off of the pressure drives
        // through the face, eps (|p_P| + |p_N|) |S_f|/delta_f times the
        // response of the mixture. The sum over the liquid and the nodes is
        // what the equation balances, and it is the sum that is judged: the
        // slope counted for a node is the response of the sum to the flux
        // of that node, not the slope of the flux of one face node where
        // the scheme combines the nodes. A side that turns on a flux of
        // round-off, on a face at rest, changes neither flux and is not
        // counted. A coupled face is counted on the side that owns it
        {
            const surfaceScalarField countedL
            (
                "countedL",
                kineticStarL + slopeL*(mSfGradp - mStar)
            );
            const surfaceScalarField& transportedL = liquid.alphaPhi();
            const surfaceScalarField& magSf = mesh.magSf();
            const surfaceScalarField& deltaCoeffs = mesh.nonOrthDeltaCoeffs();
            const labelUList& owner = mesh.owner();
            const labelUList& neighbour = mesh.neighbour();

            label nFaces = 0;

            forAll(owner, facei)
            {
                scalar difference = countedL[facei] - transportedL[facei];

                forAll(counted, nodei)
                {
                    difference +=
                        counted[nodei][facei] - transported[nodei][facei];
                }

                const scalar roundOff =
                    SMALL
                   *(mag(p_rgh[owner[facei]]) + mag(p_rgh[neighbour[facei]]))
                   *rAUf[facei]*magSf[facei]*deltaCoeffs[facei];

                if (mag(difference) > roundOff)
                {
                    nFaces++;
                }
            }

            forAll(p_rgh.boundaryField(), patchi)
            {
                const fvPatchScalarField& pp = p_rgh.boundaryField()[patchi];

                if
                (
                    !pp.coupled()
                 || !refCast<const coupledPolyPatch>(pp.patch().patch())
                    .owner()
                )
                {
                    continue;
                }

                const scalarField pOwn(pp.patchInternalField());
                const scalarField pNei(pp.patchNeighbourField());
                const scalarField& rAUfp = rAUf.boundaryField()[patchi];
                const scalarField& magSfp = magSf.boundaryField()[patchi];
                const scalarField& deltap = deltaCoeffs.boundaryField()[patchi];
                const scalarField& countedLp =
                    countedL.boundaryField()[patchi];
                const scalarField& transportedLp =
                    transportedL.boundaryField()[patchi];

                forAll(pOwn, facei)
                {
                    scalar difference =
                        countedLp[facei] - transportedLp[facei];

                    forAll(counted, nodei)
                    {
                        difference +=
                            counted[nodei].boundaryField()[patchi][facei]
                          - transported[nodei].boundaryField()[patchi]
                            [facei];
                    }

                    const scalar roundOff =
                        SMALL*(mag(pOwn[facei]) + mag(pNei[facei]))
                       *rAUfp[facei]*magSfp[facei]*deltap[facei];

                    if (mag(difference) > roundOff)
                    {
                        nFaces++;
                    }
                }
            }

            nUnsettled = returnReduce(nFaces, sumOp<label>());
        }

        if (nUnsettled == 0)
        {
            break;
        }

        // The sides counted anew at the gradient found
        mStar = mSfGradp;
    }

    if (nUnsettled > 0)
    {
        WarningInFunction
            << "flux sides not settled in nFluxSidePasses = " << maxPasses
            << " passes, unsettled faces = " << nUnsettled << endl;
    }

    if (nPasses > 1)
    {
        // Where the sides were counted anew: the passes taken, and the
        // faces on which the flux counted and the one transported differ
        // in the last, nil unless maxPasses was reached
        Info<< "Flux sides: passes = " << nPasses << ", unsettled faces = "
            << nUnsettled << endl;
    }

    p_rgh.relax();

    // The fluxes the transport carries, and the bubble pressure in them as
    // the pressure equation realized it, for the implicit holdup of the
    // next corrector: the face term as blended, times the part of it the
    // gas moves at a fixed flux of the mixture, the pressure's reaction to
    // it being in the other fluxes
    if (implicitBubblePressure() && pbOwns_.size() == nNodes)
    {
        transportedOwns_.setSize(nNodes);
        transportedNeis_.setSize(nNodes);
        transportedPbOwns_.setSize(nNodes);
        transportedPbNeis_.setSize(nNodes);

        forAll(phiOwns, nodei)
        {
            transportedOwns_.set
            (
                nodei,
                new surfaceScalarField(phiOwns[nodei])
            );
            transportedNeis_.set
            (
                nodei,
                new surfaceScalarField(phiNeis[nodei])
            );
            transportedPbOwns_.set
            (
                nodei,
                new surfaceScalarField(pbOwns_[nodei])
            );
            transportedPbNeis_.set
            (
                nodei,
                new surfaceScalarField(pbNeis_[nodei])
            );

            singleFluxBlend
            (
                nodei,
                transportedPbOwns_[nodei],
                transportedPbNeis_[nodei]
            );

            if (gasForceSharePtr_.valid())
            {
                transportedPbOwns_[nodei] *= gasForceSharePtr_();
                transportedPbNeis_[nodei] *= gasForceSharePtr_();
            }
        }
    }


    // The transport keeps every node within what its cell holds: the
    // pressure does not see the limiter, and the volume a cut flux leaves
    // is in the deficit of the next step. A limiting after the start of a
    // run asks for a smaller time step
    {
        bubbles.limitFluxes();

        const label nLimited =
            returnReduce(bubbles.fluxesLimited(), sumOp<label>());

        if (nLimited)
        {
            // The cells whose node fluxes the limiter cut, and the volume
            // flux cut from the nodes, its magnitude summed over the mesh
            Info<< bubbles.name() << ": limited flux cells = " << nLimited
                << ", cut flux = "
                << gSum(mag(bubbles.relinquishedFlux().primitiveField()))
                << " m^3/s" << endl;
        }

        const label nBounded =
            returnReduce(bubbles.scalarsBounded(), sumOp<label>());

        if (nBounded)
        {
            // The cells where the enthalpy or the composition the nodes
            // leave is bounded to what the cell holds and receives
            Info<< bubbles.name() << ": bounded scalar cells = " << nBounded
                << endl;
        }
    }


    // Update and limit the static pressure
    p = max(p_rgh + rho*gh, pMin_);
    p.correctBoundaryConditions();
    p_rgh = p - rho*gh;

    // The densities from the change of the pressure, which keeps them on
    // their equations of state, linear in the pressure: the change of p_rgh
    // misses the part of the change of the pressure the hydrostatic head
    // of the mixture makes as the bubbles move, and densities following it
    // drift from the equation of state, from which a restart rebuilds them
    liquid.thermo().correctRho(psiL*(p - p_0));
    bubbles.thermo().correctRho(psiG*(p - p_0));

    // The bubbles transported from the start of the step on the fluxes the
    // pressure gave, with the volume their mass takes at the new density,
    // the liquid's fraction what they leave and its mass from the start of
    // the step on the mass flux the pressure counted for it. The velocities
    // of the nodes after this transport are not the reference of their
    // inertia, which stays that of the start of the step (prepareStep): the
    // loop makes consistent with the pressure where the bubbles are, not
    // the momentum they carried there.
    bubbles.advect();
    bubbles.flattenVelocities(singleShare_);
    liquid.setAlpha(bubbles);
    liquid.transportMass();

    rho = liquid.alphaRho() + bubbles*rhoG;
    rho.correctBoundaryConditions();
    p_rgh = p - rho*gh;
    p_rgh.correctBoundaryConditions();

    // The velocity of the liquid in its cells is the one its face fluxes
    // give, from its flux on every face after the transports of the
    // corrector, whether or not it flows out of the cell:
    // a velocity alternating from one cell to the next, which the faces
    // cannot see, then cannot exist. Built as the predictor plus what the
    // faces add to it, the cells keep such a velocity, and its
    // interpolation to the faces makes the pressure alternate with it.
    // What the reconstruction takes out of the velocity of the cells is
    // momentum the liquid loses, nothing where it is steady.
    UL = reconstructFlux(liquid.phiOwn(), liquid.phiNei());
    UL.correctBoundaryConditions();

    // The velocity of every node: where the bubbles are dispersed, the
    // predictor plus what the faces add to it, the flux of the node on
    // the side of each face that is the cell's own less the flux of the
    // predictor on that side (on a patch the nodes leave through, what
    // the transport takes there, none entering unless the patch lets
    // them in; where the patches set the flux, what the drag adds to
    // the flux of the predictor of the cell next to the patch, with its
    // history, so that the part of the flux of a node that follows the
    // flux of the liquid through the faces adds nothing to the velocity
    // of a cell, next to a wall as inside, the velocity of the liquid in
    // the cell being the one its face fluxes give); and where they are
    // the phase itself, the one its face fluxes give, as the liquid's
    forAll(HbyAs_, nodei)
    {
        volVectorField& Ui = bubbles.U(nodei);

        const surfaceScalarField& phiOwn = bubbles.phiOwn(nodei);
        const surfaceScalarField& phiNei = bubbles.phiNei(nodei);

        surfaceScalarField dphiOwn
        (
            zeroFaceField("dphiOwn", nodei, dimVolume/dimTime)
        );
        surfaceScalarField dphiNei
        (
            zeroFaceField("dphiNei", nodei, dimVolume/dimTime)
        );

        bubbles.sideFluxes(nodei, HbyAs_[nodei], dphiOwn, dphiNei);

        dphiOwn = phiOwn - dphiOwn;
        dphiNei = phiNei - dphiNei;

        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& patch = mesh.boundary()[patchi];

            if
            (
                !patch.coupled()
             && !isA<wedgeFvPatch>(patch)
             && !bubbles.correctable(patchi)
            )
            {
                dphiOwn.boundaryFieldRef()[patchi] =
                    phiFaceOwns_[nodei].boundaryField()[patchi];
                dphiNei.boundaryFieldRef()[patchi] = Zero;
            }
        }

        // The fluxes of the node, kept for the inertia on the faces of
        // the next step
        phiLastOwns_[nodei] = phiOwn;
        phiLastNeis_[nodei] = phiNei;

        Ui =
            (1 - singleShare_)
           *(HbyAs_[nodei] + reconstructFlux(dphiOwn, dphiNei))
          + singleShare_*reconstructFlux(phiOwn, phiNei);

        Ui.correctBoundaryConditions();
    }

    const bool lastCorrector =
        pimple.finalIter() && pimple.corrPISO() == pimple.nCorrPISO();

    if (lastCorrector)
    {
        // The momentum the inertia of the residual fraction of the liquid
        // makes over the step in the cells below it, that inertia times
        // the reference velocity less the velocity found, summed over the
        // mesh [kg m/s], and the number of those cells
        const scalarField& V = mesh.V();
        const volVectorField& ULResolved = ULResolvedPtr_();
        const scalar residualAlpha = liquid.residualAlpha().value();

        vector floorMomentum(Zero);
        label nFloorCells = 0;

        forAll(V, celli)
        {
            const scalar floorMass =
                (residualAlpha - alphaLiquid[celli])*rhoL[celli];

            if (floorMass > 0)
            {
                floorMomentum +=
                    floorMass*(ULResolved[celli] - UL[celli])*V[celli];
                nFloorCells++;
            }
        }

        reduce(floorMomentum, sumOp<vector>());
        reduce(nFloorCells, sumOp<label>());

        if (floorMomentum != vector::zero)
        {
            Info<< liquid.name() << ": residual fraction momentum = "
                << floorMomentum << " kg m/s, cells = " << nFloorCells
                << endl;
        }
    }

    // The counted flux against the transport at every corrector, the measure
    // of the convergence of the correctors
    reportCountedFlux(counted, transported, nUnsettled);
}


void Foam::bubbleSystem::reportCountedFlux
(
    const PtrList<surfaceScalarField>& counted,
    const PtrList<surfaceScalarField>& transported,
    const label nUnsettled
) const
{
    // The flux of the bubbles the pressure counted on every face against
    // the one the transport carries, summed over the nodes: what the
    // correctors make vanish, the measure of their convergence, on the
    // internal faces; and the number of faces, the coupled ones included,
    // left unsettled by the last pass of the corrector, on which the flux
    // of the mixture counted and the one transported differ by more than
    // round-off
    const dispersedPhase& bubbles = bubbles_;
    const labelUList& owner = mesh_.owner();

    scalar countedDiff = 0;
    scalar countedDiffMax = 0;
    scalar transportedSum = 0;

    forAll(owner, facei)
    {
        scalar diff = 0;
        scalar sumTransported = 0;

        forAll(counted, nodei)
        {
            diff += counted[nodei][facei] - transported[nodei][facei];
            sumTransported += transported[nodei][facei];
        }

        countedDiff += mag(diff);
        countedDiffMax = max(countedDiffMax, mag(diff));
        transportedSum += mag(sumTransported);
    }

    reduce(countedDiff, sumOp<scalar>());
    reduce(countedDiffMax, maxOp<scalar>());
    reduce(transportedSum, sumOp<scalar>());

    // The flux deficit, the flux the pressure counted less the one the
    // transport carries: its magnitude summed over the faces relative to
    // that of the transported flux, and its largest on a face
    Info<< bubbles.name() << ": relative flux deficit = "
        << countedDiff/max(transportedSum, VSMALL)
        << ", flux deficit max = " << countedDiffMax
        << " m^3/s, unsettled faces = " << nUnsettled << endl;
}


void Foam::bubbleSystem::completeStep()
{
    // The part of the flux of every node on each side of every face at the
    // end of the step, before its sources, that the flux of its velocity
    // on that side does not give, for the inertia on the faces of the next
    // step. The flux of a side is kept whole, whichever way it points: the
    // velocity of a cell is rebuilt from the fluxes of its own side on all
    // its faces, so that a part left out of the history of a side is
    // momentum the node loses at every step.
    forAll(phiOldOwns_, nodei)
    {
        surfaceScalarField phiUOwn
        (
            zeroFaceField("phiUOwn", nodei, dimVolume/dimTime)
        );
        surfaceScalarField phiUNei
        (
            zeroFaceField("phiUNei", nodei, dimVolume/dimTime)
        );

        bubbles_.sideFluxes(nodei, bubbles_.U(nodei), phiUOwn, phiUNei);

        const surfaceScalarField& lastOwn = phiLastOwns_[nodei];
        const surfaceScalarField& lastNei = phiLastNeis_[nodei];

        phiOldOwns_[nodei] = lastOwn - phiUOwn;
        phiOldNeis_[nodei] = lastNei - phiUNei;

        // On a boundary that is not coupled, what the drag added to the
        // flux of the predictor of the cell next to it, its history
        // included (solvePressure)
        forAll(mesh_.boundary(), patchi)
        {
            const fvPatch& patch = mesh_.boundary()[patchi];

            if (!patch.coupled() && !isA<wedgeFvPatch>(patch))
            {
                phiDragOldOwns_[nodei].boundaryFieldRef()[patchi] =
                    phiFaceOwns_[nodei].boundaryField()[patchi];
            }
        }
    }

    // The velocity moments from the velocities of the nodes, then the
    // sources of the moments
    bubbles_.correctMoments();
    bubbles_.integrateSources();
}


void Foam::bubbleSystem::deriveLiquid()
{
    // The cells the gas of the last corrector overfilled, whose liquid
    // fraction the clip takes to zero, and across which the correctors can
    // cycle (corrector-clip-cycle); the headspace of a column is over full
    // by round-off in every corrector
    const label nClipped =
        returnReduce(liquid_.nClipped(), sumOp<label>());

    if (nClipped)
    {
        // The cells clipped in the last corrector, and the largest
        // overfill, the fraction of the gas above one in a clipped cell
        Info<< liquid_.name() << ": clipped cells = " << nClipped
            << ", overfill max = "
            << returnReduce(liquid_.largestOverfill(), maxOp<scalar>())
            << endl;
    }

    // The liquid is what the gas leaves of the unit volume, every source
    // of the gas done, and the volume the two phases leave of every cell,
    // the mass of the liquid at its density against the fraction, is what
    // the fluxes of the next step bring in
    liquid_.setAlpha(bubbles_);
    correctVolumeDeficit();

    const scalarField& V = mesh_.V();
    const scalarField& deficit = volumeDeficit_.primitiveField();

    // The volume the two phases leave of every cell at the end of the step,
    // as a fraction of the cell: its extremes over the mesh, each with the
    // centre of its cell [m], and the volume summed over the mesh [m^3]
    const vectorField& C = mesh_.C().primitiveField();

    const Tuple2<scalar, point> maxDeficit
    (
        FieldOps::findMaxData(deficit, C)
    );
    const Tuple2<scalar, point> minDeficit
    (
        FieldOps::findMinData(deficit, C)
    );

    Info<< "volumeDeficit: max = " << maxDeficit.first()
        << ", max location = " << maxDeficit.second()
        << ", min = " << minDeficit.first()
        << ", min location = " << minDeficit.second()
        << ", sum = " << gSum(deficit*V) << " m^3" << endl;

    const scalar minMass = gMin(liquid_.alphaRho().primitiveField());

    if (minMass < 0)
    {
        // Printed where negative: the least mass of the liquid per unit
        // volume of a cell
        Info<< liquid_.name() << ": mass min = " << minMass << " kg/m^3"
            << endl;
    }
}


void Foam::bubbleSystem::correctOutflowRate()
{
    // At the end of a step: the rate at which the fluxes that carried the
    // volume fractions in the step empty each cell, per unit of what it
    // holds. An explicit upwind transport keeps a quantity non-negative
    // while what leaves a cell in a step, per unit of what it holds, is at
    // most one. The mass of the liquid is carried by its mass flux
    // (continuousPhase::transportMass) and every node of the bubbles by its
    // own flux on each side of a face: per unit of what it holds, a cell
    // loses the outflow of the side of each face that is its own. The rate
    // of a cell is the largest of the liquid's and every node's, so that
    // the step times it is the Courant number of the transport, on which
    // the step is set (CourantNo.H). A step set on the velocities of the
    // phases, which do not carry the fractions, misses the flux of the
    // mixture that moves the liquid across the face of a surface.
    const fvMesh& mesh = mesh_;
    const Time& runTime = mesh.time();
    const continuousPhase& liquid = liquid_;
    const dispersedPhase& bubbles = bubbles_;

    const labelUList& owner = mesh.owner();
    const labelUList& neighbour = mesh.neighbour();
    const scalarField& V = mesh.V();

    // The outflow of a flux from every cell: on its own side of every face
    // where the flux points out of it
    auto addOutflow = [&]
    (
        scalarField& out,
        const surfaceScalarField& phiOwn,
        const surfaceScalarField& phiNei
    )
    {
        forAll(owner, facei)
        {
            out[owner[facei]] += Foam::max(phiOwn[facei], scalar(0));
            out[neighbour[facei]] -= Foam::min(phiNei[facei], scalar(0));
        }

        forAll(mesh.boundary(), patchi)
        {
            const labelUList& faceCells = mesh.boundary()[patchi].faceCells();
            const scalarField& phip = phiOwn.boundaryField()[patchi];

            forAll(faceCells, facei)
            {
                out[faceCells[facei]] += Foam::max(phip[facei], scalar(0));
            }
        }
    };

    // The liquid: its mass is carried by its mass flux, the mass of the
    // cell the flux comes from times the flux of its velocity, so what
    // leaves a cell per unit of its mass is the outflow of the flux of its
    // velocity, whatever the cell holds. Per unit of a mass floored at the
    // residual fraction, a cell of mist above a surface would be overdrawn
    // by the mass of the floor.
    scalarField outLiquid(mesh.nCells(), Zero);
    addOutflow(outLiquid, liquid.phiOwn(), liquid.phiNei());

    // Every node of the bubbles, on its own side of every face
    scalarField outBubbles(mesh.nCells(), Zero);

    for (label nodei = 0; nodei < bubbles.nNodes(); nodei++)
    {
        scalarField outNode(mesh.nCells(), Zero);
        addOutflow(outNode, bubbles.phiOwn(nodei), bubbles.phiNei(nodei));
        outBubbles = Foam::max(outBubbles, outNode);
    }

    outflowRate_.primitiveFieldRef() = Foam::max(outLiquid, outBubbles)/V;
    outflowRate_.correctBoundaryConditions();
    outflowRateSet_ = true;

    const scalar deltaT = runTime.deltaTValue();

    // The largest outflow rate of each phase times the step just taken: the
    // larger of the two is the Courant number of the fractions the next
    // step is set on (CourantNo.H)
    Info<< "Courant Number of the fractions max: " << liquid.name() << " = "
        << gMax(outLiquid/V)*deltaT << ", " << bubbles.name() << " = "
        << gMax(outBubbles/V)*deltaT << endl;

    // The factor on the step up to which the transport of the bubbles is
    // realizable, on the faces of the last transport of the step and the
    // step just taken, on which the next step is set (CourantNo.H); written
    // for a restart, which does not have those faces before its first
    // transport
    realizableDeltaTFactor_ = bubbles.realizableDeltaTFactor();
    realizableDeltaTFactorSet_ = true;

    if (runTime.writeTime())
    {
        IOdictionary transportDict
        (
            IOobject
            (
                "bubbleTransport",
                runTime.timeName(),
                "uniform",
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            )
        );

        transportDict.add("realizableDeltaTFactor", realizableDeltaTFactor_);
        transportDict.regIOobject::write();
    }
}


// ************************************************************************* //
