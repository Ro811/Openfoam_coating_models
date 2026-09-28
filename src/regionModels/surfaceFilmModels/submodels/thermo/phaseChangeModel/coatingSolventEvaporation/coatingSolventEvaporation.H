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
    Foam::coatingSolventEvaporation

Description
    Wax solvent mixture evaporation model.

SourceFiles
    coatingSolventEvaporation.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_coatingSolventEvaporation_H
#define Foam_coatingSolventEvaporation_H

#include "phaseChangeModel.H"
#include "uniformDimensionedFields.H"
#include "Function1.H"
#include "reactingCloud.H" 
#include "reactingMultiphaseCloud.H"
#include "basicReactingMultiphaseCloud.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace regionModels
{
namespace surfaceFilmModels
{

/*---------------------------------------------------------------------------*\
                    Class coatingSolventEvaporation Declaration
\*---------------------------------------------------------------------------*/

class coatingSolventEvaporation
:
    public phaseChangeModel
{
protected:

    // Protected Data

        //- Molecular weight of liquid [kg/kmol]
        uniformDimensionedScalarField Wsolvent_;

        //- Initial solvent mass-fraction
        uniformDimensionedScalarField Ysolvent0_;

        //- Solvent mass-fraction
        volScalarField Ysolvent_;

        //- Minimum film height for model to be active
        const scalar deltaMin_;

        //- Length of plate [m]
        const scalar L_;

        //- Width of plate [m]
        const scalar W_;

        //- Boiling temperature factor
        //  Used to set max limit on temperature to Tb*TbFactor
        const scalar TbFactor_;

        //- Switch to treat YInf as zero
        bool YInfZero_;

        //- Activity coefficient as a function of solvent mole fraction
        autoPtr<Function1<scalar>> activityCoeff_;
        
        //- Normal vector of the plane used to define the film region
        vector filmPlaneNormal_;
        
        //- Cutoff distance from the plane used to define the film region
        scalar filmPlaneCutoff_;

        //- Molar mass of air [kg/kmol]
        const scalar Wvap;


    // Protected Member Functions

        //- Return Sherwood number as a function of Reynolds and Schmidt numbers
        scalar Sh(const scalar Re, const scalar Sc) const;

        template<class YInfType>
        void correctModel
        (
            const scalar dt,
            scalarField& availableMass,
            scalarField& dMass,
            scalarField& dEnergy,
            const YInfType& YInf
        );

        //- No copy construct
        coatingSolventEvaporation(const coatingSolventEvaporation&) = delete;

        //- No copy assignment
        void operator=(const coatingSolventEvaporation&) = delete;


public:

    //- Runtime type information
    TypeName("coatingSolventEvaporation");


    // Constructors

        //- Construct from surface film model
        coatingSolventEvaporation
        (
            surfaceFilmRegionModel& film,
            const dictionary& dict
        );


    //- Destructor
    virtual ~coatingSolventEvaporation();


    // Member Functions

        //- Correct
        virtual void correctModel
        (
            const scalar dt,
            scalarField& availableMass,
            scalarField& dMass,
            scalarField& dEnergy
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace surfaceFilmModels
} // End namespace regionModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
