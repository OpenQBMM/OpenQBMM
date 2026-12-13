/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2018 OpenFOAM Foundation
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
    Foam::interfacialTransfer::interfaceCompositionModels::Henry

Description
    Henry's law: the concentration of a dissolved species in the liquid at
    the interface is proportional to its concentration in the gas,
    \f$c^*_L = k c_G\f$. The solubility \f$k = c^*_L/c_G\f$, liquid over
    gas, is dimensionless, that of the multiphase solvers of OpenFOAM. With
    \f$H^{cp} = c_L/p\f$ the solubility on the partial pressure,
    \f$k = H^{cp} R T\f$, and with the dependence of \f$H^{cp}\f$ on the
    temperature of the interface after van 't Hoff

    \f[
        k(T) = k_{ref} \frac{T}{T_{ref}}
            \exp\left(C \left(\frac{1}{T}
          - \frac{1}{T_{ref}}\right)\right)
    \f]

    with \f$k_{ref}\f$ the solubility at \f$T_{ref}\f$ and
    \f$C = d \ln H^{cp}/d(1/T) = -\Delta_{sol} H/R\f$ the van 't Hoff
    constant, taken constant, as tabulated by Sander (2015). At 25 C, k is
    about 0.032 for oxygen, 0.016 for nitrogen and 0.83 for carbon dioxide
    in water, and C 1700, 1300 and 2400 K. C = 0 gives \f$H^{cp}\f$
    independent of the temperature.

    Reference
    \verbatim
        "Compilation of Henry's law constants (version 4.0) for water as
        solvent"
        R Sander
        Atmospheric Chemistry and Physics
        Volume 15, Pages 4399-4981, 2015
    \endverbatim

Usage
    \verbatim
    interfaceComposition
    {
        type            Henry;
        species         (CO2 O2);
        k               (0.83 0.032);
        C               (2400 1700);
        Tref            298.15;
    }
    \endverbatim

    \table
        Property | Description                          | Required | Default
        species  | Dissolving species                   | yes      |
        k        | Solubility of every species at Tref  | yes      |
        C        | van 't Hoff constant of H^cp [K]     | no       | zeros
        Tref     | Reference temperature [K]            | no       | 298.15
    \endtable

SourceFiles
    Henry.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferHenryInterfaceComposition_H
#define interfacialTransferHenryInterfaceComposition_H

#include "interfaceCompositionModel.H"
#include "scalarList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace interfaceCompositionModels
{

/*---------------------------------------------------------------------------*\
                            Class Henry Declaration
\*---------------------------------------------------------------------------*/

class Henry
:
    public interfaceCompositionModel
{
    // Private data

        //- The dimensionless solubility of every species at Tref
        const scalarList kRef_;

        //- The van 't Hoff constant d ln H^cp/d(1/T) of the solubility on
        //  the partial pressure of every species [K]
        const scalarList C_;

        //- The temperature the solubilities are given at
        const scalar Tref_;


public:

    //- Runtime type information
    TypeName("Henry");


    // Constructors

        //- Construct from the dictionary of the model
        Henry(const dictionary& dict);


    //- Destructor
    virtual ~Henry();


    // Member Functions

        //- The dimensionless solubility of a species at a temperature
        virtual scalar k(const label speciei, const scalar T) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace interfaceCompositionModels
} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
