/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2017 OpenFOAM Foundation
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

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
    Foam::regionModels::surfaceFilmModels::kriegerDougherty

Description
    Wax solvent mixture viscosity model.

SourceFiles
    kriegerDougherty.C

\*---------------------------------------------------------------------------*/

#ifndef kriegerDougherty_H
#define kriegerDougherty_H

#include "filmViscosityModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace regionModels
{
namespace surfaceFilmModels
{

/*---------------------------------------------------------------------------*\
                    Class kriegerDougherty Declaration
\*---------------------------------------------------------------------------*/

class kriegerDougherty
:
    public filmViscosityModel
{
    // Private member functions

        //- Correct the mixture viscosity
        void correctMu();

        //- No copy construct
        kriegerDougherty(const kriegerDougherty&) = delete;

        //- No copy assignment
        void operator=(const kriegerDougherty&) = delete;


protected:

    // Protected data

        //- Wax viscosity
        const double muIntrinsic_;

        //- Solvent viscosity
        volScalarField muSolvent_;

        //- water T(dependence)
        volScalarField muWater_;

        //- Thermal effect
        volScalarField alpha_term_;

        //- Solvent viscosity model
        autoPtr<filmViscosityModel> muSolventModel_;

        // - Maximum solid packing
        const double phiMax_;

        // - Thermal effect coeff
        const double alpha_;


public:

    //- Runtime type information
    TypeName("kriegerDougherty");


    // Constructors

        //- Construct from surface film model
        kriegerDougherty
        (
            surfaceFilmRegionModel& film,
            const dictionary& dict,
            volScalarField& mu
        );


    //- Destructor
    virtual ~kriegerDougherty() = default;


    // Member Functions

        //- Correct
        virtual void correct
        (
            const volScalarField& p,
            const volScalarField& T
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace surfaceFilmModels
} // End namespace regionModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
