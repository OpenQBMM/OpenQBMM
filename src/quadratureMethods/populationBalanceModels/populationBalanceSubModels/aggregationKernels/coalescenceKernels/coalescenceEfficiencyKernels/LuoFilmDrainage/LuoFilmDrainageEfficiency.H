/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2019 OpenFOAM Foundation
    Copyright (C) 2020 OpenCFD Ltd.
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

Class
    Foam::populationBalanceSubModels::aggregationKernels::
    coalescenceEfficiencyKernels::LuoFilmDrainage

Description
    Efficiency of coalescence of Luo (1993): the film between two bubbles
    the turbulence brings together drains by inertia (Chesters 1991) in the
    time the bubbles stay in contact,
    \f[
        P_c = \exp\left[
            - C_1
              \frac{\left[0.75 (1 + \xi^2)(1 + \xi^3)\right]^{1/2}}
                   {(\rho_d/\rho_c + C_{vm})^{1/2} (1 + \xi)^3}
              \left(\frac{\rho_c d_i u_{ij}^2}{\sigma}\right)^{1/2}
        \right],
    \f]
    with \f$\xi = d_i/d_j\f$, the approach velocity
    \f$u_{ij} = \sqrt{\beta} \epsilon_c^{1/3} (d_i^{2/3} +
    d_j^{2/3})^{1/2}\f$, \f$\sigma\f$ the surface tension, \f$\rho_c\f$
    and \f$\epsilon_c\f$ the density and dissipation rate of the continuous
    phase, and \f$\rho_d\f$ the field thermo:rho.\<dispersedPhase\>, the
    mean over the nodes where they carry their own densities.

    References
    \verbatim
        "Coalescence, breakup and liquid circulation in bubble column
        reactors"
        H Luo
        PhD Thesis, The Norwegian Institute of Technology, Trondheim, 1993

        "The modelling of coalescence processes in fluid-liquid dispersions:
        a review of current understanding"
        A K Chesters
        Chemical Engineering Research and Design
        Volume 69, Pages 259-270, 1991
    \endverbatim

Usage
    \verbatim
    aggregationKernel
    {
        aggregationKernel   coalescence;
        continuousPhase     water;
        dispersedPhase      air;
        frequency           Luo;
        efficiency          LuoFilmDrainage;
        beta                2.05;   // 2.05 by default
        Cvm                 0.5;    // 0.5 by default
        sigma               0.07;

        efficiencyCoeffs
        {
            C1              1;      // 1 by default
        }
    }
    \endverbatim

SourceFiles
    LuoFilmDrainageEfficiency.C

\*---------------------------------------------------------------------------*/

#ifndef LuoFilmDrainageEfficiency_H
#define LuoFilmDrainageEfficiency_H

#include "coalescenceEfficiencyKernel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace aggregationKernels
{
namespace coalescenceEfficiencyKernels
{

/*---------------------------------------------------------------------------*\
                      Class LuoFilmDrainage Declaration
\*---------------------------------------------------------------------------*/

class LuoFilmDrainage
:
    public coalescenceEfficiencyKernel
{
    // Private data

        //- Name of the dispersed phase
        const word dispersedPhase_;

        //- Coefficient
        const scalar C1_;

        //- Coefficient of the velocity of an eddy
        const scalar beta_;

        //- Virtual mass coefficient
        const scalar Cvm_;

        //- Surface tension
        const dimensionedScalar sigma_;

        //- Turbulent dissipation rate of the continuous phase
        volScalarField epsilonc_;

        //- Density of the continuous phase
        volScalarField rhoc_;

        //- Density of the dispersed phase
        volScalarField rhod_;


public:

    //- Runtime type information
    TypeName("LuoFilmDrainage");


    // Constructors

        //- Construct from components
        LuoFilmDrainage
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const word& continuousPhase
        );


    //- Destructor
    virtual ~LuoFilmDrainage();


    // Member Functions

        //- Take the properties of the two phases of the step
        virtual void update
        (
            const fluidThermo& thermo,
            const turbulenceModel& turb
        );

        //- The efficiency of coalescence of two bubbles
        virtual scalar Pc
        (
            const scalar& d1,
            const scalar& d2,
            const vector& Ur,
            const label celli
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace coalescenceEfficiencyKernels
} // End namespace aggregationKernels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
