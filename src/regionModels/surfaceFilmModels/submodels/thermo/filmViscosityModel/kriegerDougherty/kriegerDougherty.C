/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2017 OpenFOAM Foundation
    Copyright (C) 2023 OpenCFD Ltd.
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

\*---------------------------------------------------------------------------*/

#include "kriegerDougherty.H"
#include "kinematicSingleLayer.H"
#include "coatingSolventEvaporation.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace regionModels
{
namespace surfaceFilmModels
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(kriegerDougherty, 0);

addToRunTimeSelectionTable
(
    filmViscosityModel,
    kriegerDougherty,
    dictionary
);


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void kriegerDougherty::correctMu()
{
    const kinematicSingleLayer& film = filmType<kinematicSingleLayer>();


    // const auto& Ysolvent0 =
    //     film.regionMesh().lookupObject<uniformDimensionedScalarField>
    //     (
    //         IOobject::scopedName(waxSolventEvaporation::typeName, "Ysolvent0")
    //     );

    const auto& Ysolvent =
        film.regionMesh().lookupObject<volScalarField>
        (
            IOobject::scopedName(coatingSolventEvaporation::typeName, "Ysolvent")
        );


    // 1. Base term (safeguard for negative base)
    auto baseTerm = max(1.0 - ((1.0 - Ysolvent) * alpha_term_ / phiMax_), 1e-5);

    // 2. Viscosity calculation
    mu_ = muWater_ * pow(baseTerm, -muIntrinsic_ * phiMax_);

    // 3. Safety ceiling for viscosity (solidification cap)
    mu_ = min(mu_, dimensionedScalar("muMax", mu_.dimensions(), 5e3));

    mu_.correctBoundaryConditions();
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

kriegerDougherty::kriegerDougherty
(
    surfaceFilmRegionModel& film,
    const dictionary& dict,
    volScalarField& mu
)
:
    filmViscosityModel(typeName, film, dict, mu),
    muIntrinsic_
    (

        readScalar(coeffDict_.lookup("muIntrinsic"))

    ),

    muSolvent_
    (
        IOobject
        (
            IOobject::scopedName(typeName, "muSolvent"),
            film.regionMesh().time().timeName(),
            film.regionMesh().thisDb(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE,
            IOobject::REGISTER
        ),
        film.regionMesh(),
        dimensionedScalar(dimDynamicViscosity, Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    muWater_
    (
        IOobject
        (
            "muWater",
            film.regionMesh().time().timeName(),
            film.regionMesh().thisDb(),
            IOobject::NO_READ,    // Calculated via T, no file needed in 0/
            IOobject::AUTO_WRITE,
            IOobject::REGISTER   // Saves to time directories for post-processing
        ),
        film.regionMesh(),
        dimensionedScalar(dimDynamicViscosity, Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    alpha_term_
    (
        IOobject
        (
            "alpha_term",
            film.regionMesh().time().timeName(),
            film.regionMesh().thisDb(),
            IOobject::NO_READ,    // Calculated via T, no file needed in 0/
            IOobject::AUTO_WRITE,
            IOobject::REGISTER   // Saves to time directories for post-processing
        ),
        film.regionMesh(),
        dimensionedScalar(dimless, Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    muSolventModel_
    (
        filmViscosityModel::New
        (
            film,
            coeffDict_.subDict("muSolvent"),
            muSolvent_
        )
    ),
    phiMax_
    (
        readScalar(coeffDict_.lookup("phiMax"))
    ),
    alpha_
    (
        readScalar(coeffDict_.lookup("alpha"))
    )
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void kriegerDougherty::correct
(
    const volScalarField& p,
    const volScalarField& T
)
{
    // or explicitly adding a dimensioned scalar to cancel units.
    volScalarField T_dimensionless = T / dimensionedScalar("1K", dimTemperature, 1.0);

    // 2. Evaluate the empirical equation using standard OpenFOAM field math
    volScalarField exponent = 247.8 / (T_dimensionless - 140.0);
    
    // 3. Assign to muWater_ and explicitly apply the target viscosity dimensions
    muWater_ = dimensionedScalar("mu_const", dimMass/dimLength/dimTime, 2.414e-5) 
               * pow(10, exponent);
    alpha_term_ = 1 +  alpha_ * (T_dimensionless - 293.15);
    muSolventModel_->correct(p, T);

    correctMu();
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace surfaceFilmModels
} // End namespace regionModels
} // End namespace Foam

// ************************************************************************* //
