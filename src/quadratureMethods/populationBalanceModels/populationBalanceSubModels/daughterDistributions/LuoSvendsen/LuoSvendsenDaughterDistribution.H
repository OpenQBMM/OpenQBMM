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

Class
    Foam::populationBalanceSubModels::daughterDistributions::
        LuoSvendsenDaughterDistribution

Description
    Daughter distribution of the binary breakup of drops and bubbles by
    turbulent eddies of Luo and Svendsen (1996), Eq. 29: the number of
    daughters of volume fraction f per breakup of a parent of diameter d,
    \f[
        h(f; d) = \frac{2 \, \omega(d, f)}
                       {\int_0^1 \omega(d, f) \, \mathrm{d}f},
    \f]
    with \f$ \omega(d, f) \f$ the rate of breakup of the parent into the
    volume fractions f and 1 - f of LuoSvendsenBreakup. The moments are
    \f[
        \overline{b}_k = \xi^k \int_0^1 f^{k/3} h(f; d) \, \mathrm{d}f
    \f]
    on a length abscissa \f$ \xi \f$ of the parent, with \f$ f^k \f$ in
    place of \f$ f^{k/3} \f$ on a volume or a mass abscissa. A parent breaks
    into two daughters, \f$ \overline{b}_0 = 2 \f$, and conserves its
    volume. The distribution depends on the diameter and the cell of the
    parent (cellMD, cellMDMass), not on the size abscissa alone.

    Reference
    \verbatim
        "Theoretical model for drop and bubble breakup in turbulent
        dispersions"
        H Luo, H F Svendsen
        AIChE Journal
        Volume 42, Issue 5, Pages 1225-1233, 1996
    \endverbatim

Usage
    \verbatim
    daughterDistribution
    {
        daughterDistribution LuoSvendsen;
    }
    \endverbatim

    The entries of LuoSvendsenBreakup are read from this dictionary or,
    where it has none, from the breakup kernel that holds it.

See also
    Foam::populationBalanceSubModels::LuoSvendsenBreakup
    Foam::populationBalanceSubModels::breakupKernels::LuoSvendsen

SourceFiles
    LuoSvendsenDaughterDistribution.C

\*---------------------------------------------------------------------------*/

#ifndef LuoSvendsenDaughterDistribution_H
#define LuoSvendsenDaughterDistribution_H

#include "daughterDistribution.H"
#include "LuoSvendsenBreakup.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace daughterDistributions
{

/*---------------------------------------------------------------------------*\
               Class LuoSvendsenDaughterDistribution Declaration
\*---------------------------------------------------------------------------*/

class LuoSvendsenDaughterDistribution
:
    public daughterDistribution
{
    // Private data

        //- The breakup model
        LuoSvendsenBreakup breakup_;


public:

    //- Runtime type information
    TypeName("LuoSvendsen");


    // Constructors

        //- Construct from a dictionary and the mesh
        LuoSvendsenDaughterDistribution
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~LuoSvendsenDaughterDistribution();


    // Member Functions

        //- Take the properties of the continuous phase of the step
        virtual void preUpdate();

        //- A fatal error: the distribution needs the diameter and the cell
        //  of the parent, which cellMD takes
        virtual scalar mD
        (
            const label& order,
            const scalar& abscissa
        ) const;

        //- A fatal error: the distribution needs the diameter and the cell
        //  of the parent, which cellMDMass takes
        virtual scalar mDMass
        (
            const label& order,
            const scalar& abscissa
        ) const;

        //- Moment of the daughters of a parent of the given length abscissa
        //  and diameter in a cell
        virtual scalar cellMD
        (
            const label& order,
            const scalar& abscissa,
            const scalar& d,
            const label celli
        ) const;

        //- Moment of the daughters of a parent of the given volume or mass
        //  abscissa and diameter in a cell
        virtual scalar cellMDMass
        (
            const label& order,
            const scalar& abscissa,
            const scalar& d,
            const label celli
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace daughterDistributions
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
