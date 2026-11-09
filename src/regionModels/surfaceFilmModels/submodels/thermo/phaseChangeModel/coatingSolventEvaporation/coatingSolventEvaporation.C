/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2017 OpenFOAM Foundation
    Copyright (C) 2020-2023 OpenCFD Ltd.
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

#include "coatingSolventEvaporation.H"
#include "addToRunTimeSelectionTable.H"
#include "thermoSingleLayer.H"
#include "zeroField.H"

#include "fvmDdt.H"
#include "fvmDiv.H"
#include "fvcDiv.H"
#include "fvmSup.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace regionModels
{
namespace surfaceFilmModels
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(coatingSolventEvaporation, 0);

addToRunTimeSelectionTable
(
    phaseChangeModel,
    coatingSolventEvaporation,
    dictionary
);

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

scalar coatingSolventEvaporation::Sh
(
    const scalar Re,
    const scalar Sc
) const
{
    if (Re < 5.0E+05)
    {
        return 0.664*sqrt(Re)*cbrt(Sc);
    }
    else
    {
        return 0.037*pow(Re, 0.8)*cbrt(Sc);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

coatingSolventEvaporation::coatingSolventEvaporation
(
    surfaceFilmRegionModel& film,
    const dictionary& dict
)
:
    phaseChangeModel(typeName, film, dict),
    Wsolvent_
    (
        IOobject
        (
            IOobject::scopedName(typeName, "Wsolvent"),
            film.regionMesh().time().constant(),
            film.regionMesh().thisDb(),
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            IOobject::REGISTER
        ),
        coeffDict_.get<scalar>("Wsolvent")
    ),
    Ysolvent0_
    (
        IOobject
        (
            IOobject::scopedName(typeName, "Ysolvent0"),
            film.regionMesh().time().constant(),
            film.regionMesh().thisDb(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            IOobject::REGISTER
        )
    ),
    Ysolvent_
    (
        IOobject
        (
            IOobject::scopedName(typeName, "Ysolvent"),
            film.regionMesh().time().timeName(),
            film.regionMesh().thisDb(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE,
            IOobject::REGISTER
        ),
        film.regionMesh()
    ),
    deltaMin_(coeffDict_.get<scalar>("deltaMin")),
    L_(coeffDict_.get<scalar>("L")),
    W_(coeffDict_.get<scalar>("W")),
    TbFactor_(coeffDict_.getOrDefault<scalar>("TbFactor", 1.1)),
    YInfZero_(coeffDict_.getOrDefault("YInfZero", false)),
    activityCoeff_
    (
        Function1<scalar>::New("activityCoeff", coeffDict_, &film.regionMesh())
    ),
    filmPlaneNormal_
    (
        coeffDict_.lookup("filmPlaneNormal")
    ),

    filmPlaneCutoff_
    (
        coeffDict_.get<scalar>("filmPlaneCutoff")
    ),
    Wvap
    (
        coeffDict_.get<scalar>("Wvap")
    )
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

coatingSolventEvaporation::~coatingSolventEvaporation()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

template<class YInfType>
void coatingSolventEvaporation::correctModel
(
    const scalar dt,
    scalarField& availableMass,
    scalarField& dMass,
    scalarField& dEnergy,
    const YInfType& YInf
)
{
    const thermoSingleLayer& film = filmType<thermoSingleLayer>();

    const fvMesh& primaryMesh = this->film().primaryMesh();

    const volScalarField& delta = film.delta();
    const volScalarField& deltaRho = film.deltaRho();
    const surfaceScalarField& phi = film.phi();

    // Set local thermo properties
    const filmThermoModel& filmThermo = film.filmThermo();

    // Retrieve fields from film model
    const scalarField& pInf = film.pPrimary();
    const scalarField& T = film.T();
    const scalarField& hs = film.hs();
    const scalarField& rho = film.rho();
    const scalarField& rhoInf = film.rhoPrimary();
    const scalarField& muInf = film.muPrimary();
    const scalarField& magSf = film.magSf();
    const vectorField dU(film.UPrimary() - film.Us());
    const scalarField limMass
    (
        max(scalar(0), availableMass - deltaMin_*rho*magSf)
    );

    const scalar Wsolvent = Wsolvent_.value();

    auto tevapRateCoeff = volScalarField::Internal::New
    (
        IOobject::scopedName(typeName, "evapRateCoeff"),
        film.regionMesh(),
        dimensionedScalar(dimDensity*dimVelocity, Zero)
    );
    auto& evapRateCoeff = tevapRateCoeff.ref();

    auto tevapRateInf = volScalarField::Internal::New
    (
        IOobject::scopedName(typeName, "evapRateInf"),
        film.regionMesh(),
        dimensionedScalar(dimDensity*dimVelocity, Zero)
    );
    auto& evapRateInf = tevapRateInf.ref();

    bool filmPresent = false;

    forAll(dMass, celli)
    {
        if (delta[celli] > deltaMin_)
        {
            filmPresent = true;

            // Primary region density [kg/m3]
            const scalar rhoInfc = rhoInf[celli];

            // Cell pressure [Pa]
            const scalar pc = pInf[celli];

            const scalar Ysolvent = Ysolvent_[celli];


            // Calculate the boiling temperature
            const scalar Tb = filmThermo.Tb(pc);

            // Local temperature - impose lower limit of 200 K for stability
            const scalar Tloc = min(TbFactor_*Tb, max(200.0, T[celli]));

            const scalar pPartialCoeff
            (
                filmThermo.pv(pc, Tloc)
            );

            scalar XsCoeff = pPartialCoeff/pc;

            // Vapour phase mole fraction of solvent at interface
            scalar Xs = XsCoeff;

            if (Xs > 1)
            {
                WarningInFunction
                    << "Solvent vapour pressure > ambient pressure"
                    << endl;

                XsCoeff /= Xs;
                Xs = 1;
            }

            // Vapour phase mass fraction of solvent at the interface
            const scalar YsCoeff
            (
                (XsCoeff * Wsolvent)/(XsCoeff*Wsolvent + (1 - Xs)*Wvap)
            );

            // Interface density [kg/m^3]
            const scalar rhoInt = (pPartialCoeff * Wsolvent / (8.3145 * 1000.0 * Tloc)) 
            + (((pc - pPartialCoeff) * Wvap) / (8.3145 * 1000.0 * Tloc));

            const scalar drho = max(2 * (rhoInfc - rhoInt) / (rhoInfc + rhoInt), 0);

            // Primary region viscosity [Pa.s]
            const scalar muInfc = muInf[celli];

            // Reynolds number
            const scalar Re = rhoInfc*mag(dU[celli])*W_/muInfc;

            // Vapour diffusivity [m2/s]
            const scalar Dab = filmThermo.D(pc, Tloc);

            // Schmidt number
            const scalar Sc = muInfc/(rhoInfc*(Dab + ROOTVSMALL));

            // Sherwood number
            scalar Sh = this->Sh(Re, Sc);

            // Natural convection length
            const scalar Lnatural = (L_ * W_) / (2. * (L_ + W_));

            // Kinematic viscosity
            const scalar nuInfc = muInfc / rhoInfc;

            // Grashof number
            const scalar Gr = (9.81 * drho * Lnatural * Lnatural * Lnatural) / (nuInfc * nuInfc);

            // Richardson number
            const scalar Ri = Gr / ((Re + ROOTVSMALL) * (Re + ROOTVSMALL));

            // Forced convection (default)
            scalar Lchar = W_;

            // Mixed

            if ((Ri >= 0.1) & (Ri < 10))
            {
                Lchar = W_;
                const scalar Ra = (9.81 * drho * Lchar * Lchar * Lchar) / (nuInfc * Dab);
                
                if (Ra < 1.0E+07)
                {
                    scalar Sh_nat = 0.54 * pow(Ra, 0.25);
                    Sh = pow(pow(Sh_nat, 3.5) + pow(Sh, 3.5), 1.0 / 3.5);
                }

                else
                {
                    scalar Sh_nat = 0.15 * pow(Ra, 1.0 / 3.0);
                    Sh = pow(pow(Sh_nat, 3.5) + pow(Sh, 3.5), 1.0 / 3.5);
                }
            }


            else if (Ri >= 10)
            {
                Lchar = Lnatural; // Area/Perimeter
                const scalar Ra = (9.81 * drho * Lchar * Lchar * Lchar) / (nuInfc * Dab);
                
                if (Ra < 1.0E+07)
                {
                    Sh = 0.54 * pow(Ra, 0.25);
                }

                else
                {
                    Sh = 0.15 * pow(Ra, 1.0 / 3.0);
                }
            }

            // Mass transfer coefficient [m/s]
            evapRateCoeff[celli] = rhoInfc*Sh*Dab/(Lchar + ROOTVSMALL);

            // Solvent mass transfer (saturated interface, wax is solid)
            scalar dm
            (
                max
                (
                    dt*magSf[celli]
                   *evapRateCoeff[celli]*(YsCoeff - YInf[celli]),
                    0
                )
            );

            if (Ysolvent < 1e-3)
            {
                evapRateCoeff[celli] = 0;
                dm = 0;
            }

            if (dm > Ysolvent * limMass[celli])
            {
                evapRateCoeff[celli] *= limMass[celli]/dm;
            }

            evapRateInf[celli] = evapRateCoeff[celli]*YInf[celli];
            evapRateCoeff[celli] *= YsCoeff;

            // hVap[celli] = filmThermo.hl(pc, Tloc);
        }
    }

    reduce(filmPresent, orOp<bool>());          // Communicate with other processors the value of filmPresent

    const dimensionedScalar deltaRho0Bydt
    (
        "deltaRho0",
        deltaRho.dimensions()/dimTime,
        ROOTVSMALL/dt
    );

    volScalarField::Internal impingementRate
    (
        max
        (
           -film.rhoSp()(),
            dimensionedScalar(film.rhoSp().dimensions(), Zero)
        )
    );

    if (filmPresent)
    {

        scalar YliquidAvg = Ysolvent0_.value();

        // 1. Safely check if the cloud is registered in the mesh database
        if (primaryMesh.foundObject<reactingCloud>("reactingCloud1"))
        {
            const reactingCloud& parcelCloud = 
                primaryMesh.lookupObject<reactingCloud>("reactingCloud1");

            const basicReactingMultiphaseCloud& parcels = 
                dynamicCast<const basicReactingMultiphaseCloud>(parcelCloud);

            
            if (parcels.solution().active())
            {
                const auto& composition = parcels.composition();
                const label idLiquid = composition.idLiquid();
                
                // Compute the average solvent mass fraction in the film region defined by the plane and cutoff distance
                scalar massSum = 0.0;
                scalar YmassSum = 0.0;

                forAllConstIter(basicReactingMultiphaseCloud, parcels, iter)
                {
                    
                    const auto& p = iter();

                    const point& xp = p.position();

                    const scalar d =
                        (filmPlaneNormal_.x()*xp.x() + filmPlaneNormal_.y()*xp.y() + filmPlaneNormal_.z()*xp.z())
                    /sqrt(filmPlaneNormal_.x()*filmPlaneNormal_.x() + filmPlaneNormal_.y()*filmPlaneNormal_.y() + filmPlaneNormal_.z()*filmPlaneNormal_.z());

                    if (mag(d) < filmPlaneCutoff_)
                    {
                        const scalar mp = p.mass();
                        const scalar YL = p.Y()[idLiquid];

                        massSum += mp;
                        YmassSum += mp*YL;
                    }
                }
                reduce(massSum, sumOp<scalar>());
                reduce(YmassSum, sumOp<scalar>());

                if (massSum > SMALL)
                {
                    YliquidAvg = YmassSum/massSum;
                }
            }
        }

        // Solve for the solvent mass fraction
        fvScalarMatrix YsolventEqn
        (
            fvm::ddt(deltaRho, Ysolvent_)
          + fvm::div(phi, Ysolvent_)
         ==
            deltaRho0Bydt*Ysolvent_()

          + (evapRateInf - evapRateCoeff) * (1 - Ysolvent_())

            // Include the effect of the impinging droplets
            // added with Ysolvent = Ysolvent0
          + impingementRate*YliquidAvg

          - fvm::Sp
            (
                deltaRho0Bydt
              + film.rhoSp()()
              + impingementRate,
                Ysolvent_
            )
        );

        YsolventEqn.relax();
        YsolventEqn.solve();

        Ysolvent_.clamp_range(zero_one{});

        scalarField dm
        (
            dt*magSf*(evapRateCoeff - evapRateInf)
        );

        dMass += dm;

        // Heat is assumed to be removed by heat-transfer to the wall
        // so the energy remains unchanged by the phase-change.
        dEnergy += dm*hs;

        // Latent heat [J/kg]
        // dEnergy += dm*(hs[celli] + hVap);
    }
}


void coatingSolventEvaporation::correctModel
(
    const scalar dt,
    scalarField& availableMass,
    scalarField& dMass,
    scalarField& dEnergy
)
{
    if (YInfZero_)
    {
        correctModel(dt, availableMass, dMass, dEnergy, zeroField());
    }
    else
    {
        const thermoSingleLayer& film = filmType<thermoSingleLayer>();
        const label vapId = film.thermo().carrierId(film.filmThermo().name());
        const scalarField& YInf = film.YPrimary()[vapId];

        correctModel(dt, availableMass, dMass, dEnergy, YInf);
    }
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace surfaceFilmModels
} // End namespace regionModels
} // End namespace Foam

// ************************************************************************* //
