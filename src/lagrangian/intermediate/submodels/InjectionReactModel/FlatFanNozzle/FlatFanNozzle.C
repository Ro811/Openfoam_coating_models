/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2015-2021 OpenCFD Ltd.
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

#include "FlatFanNozzle.H"
#include "Function1.H"
#include "unitConversion.H"
#include "distributionModel.H"
#include "axisAngleRotation.H"
#include <fstream>
#include <sstream>
#include <string>
#include "MathFunctions.H"
#include "mathematicalConstants.H"
 #include "error.H"
 #include <cmath>
 #include <limits>
 
 using namespace Foam::constant::mathematical;

using namespace Foam::constant;


template<class CloudType>
const Foam::Enum
<
    typename Foam::FlatFanNozzle<CloudType>::injectionMethod
>
Foam::FlatFanNozzle<CloudType>::injectionMethodNames
({
    { injectionMethod::imPoint, "point" },
    { injectionMethod::imDisc, "disc" },
    { injectionMethod::imDiscSegments, "discSegments" },
    { injectionMethod::imArc, "arc" },
});

template<class CloudType>
const Foam::Enum
<
    typename Foam::FlatFanNozzle<CloudType>::distributionType
>
Foam::FlatFanNozzle<CloudType>::distributionTypeNames
({
    { distributionType::dtUniform, "uniform" },
    { distributionType::dtTapered, "tapered" },
});


template<class CloudType>
const Foam::Enum
<
    typename Foam::FlatFanNozzle<CloudType>::flowType
>
Foam::FlatFanNozzle<CloudType>::flowTypeNames
({
    { flowType::ftConstantVelocity, "constantVelocity" },
    { flowType::ftPressureDrivenVelocity, "pressureDrivenVelocity" },
    { flowType::ftFlowRateAndDischarge, "flowRateAndDischarge" },
});


// * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
void Foam::FlatFanNozzle<CloudType>::setInjectionGeometry()
{
    const auto& mesh = this->owner().mesh();

    // Position
    positionVsTime_.reset
    (
        Function1<vector>::New("position", this->coeffDict(), &mesh)
    );

    positionVsTime_->userTimeToTime(this->owner().time());

    if (positionVsTime_->constant())
    {
        position_ = positionVsTime_->value(0);
    }

    // Direction
    directionVsTime_.reset
    (
        Function1<vector>::New("direction", this->coeffDict(), &mesh)
    );

    this->coeffDict().readEntry("fanDirection", fanDirection_);
    fanDirection_.normalise();

    directionVsTime_->userTimeToTime(this->owner().time());

    if (directionVsTime_->constant())
    {
        direction_ = directionVsTime_->value(0);
        direction_.normalise();

        Random& rndGen = this->owner().rndGen();

        // Determine direction vectors tangential to direction
        vector tangent = Zero;
        scalar magTangent = 0.0;

        while(magTangent < SMALL)
        {
            vector v = rndGen.globalSample01<vector>();

            tangent = v - (v & direction_)*direction_;
            magTangent = mag(tangent);
        }

        tanVec1_ = tangent/magTangent;
        tanVec2_ = direction_^tanVec1_;
    }
    virtualOrigin_ = positionVsTime_->value(0) - (outerDiameter_ / (2.0 * tan(degToRad(thetaOuter_->value(0))))) * direction_;
}


template<class CloudType>
void Foam::FlatFanNozzle<CloudType>::setFlowType()
{
    switch (flowType_)
    {
        case flowType::ftConstantVelocity:
        {
            this->coeffDict().readEntry("UMag", UMag_);
            break;
        }
        case flowType::ftPressureDrivenVelocity:
        {
            Pinj_.reset
            (
                Function1<scalar>::New
                (
                    "Pinj",
                    this->coeffDict(),
                    &this->owner().mesh()
                )
            );
            Pinj_->userTimeToTime(this->owner().time());

            Cd_.reset
            (
                Function1<scalar>::New
                (
                    "Cd",
                    this->coeffDict(),
                    &this->owner().mesh()
                )
            );
            Cd_->userTimeToTime(this->owner().time());
            break;
        }
        case flowType::ftFlowRateAndDischarge:
        {
            Cd_.reset
            (
                Function1<scalar>::New
                (
                    "Cd",
                    this->coeffDict(),
                    &this->owner().mesh()
                )
            );
            Cd_->userTimeToTime(this->owner().time());
            break;
        }
        default:
        {
            FatalErrorInFunction
                << "Unhandled flow type "
                << flowTypeNames[flowType_]
                << exit(FatalError);
        }
    }
}

template<class CloudType>
double Foam::FlatFanNozzle<CloudType>::interpolateCDFInverse(double x)
{
    // Obtain step size for interpolation
    double stepSize = cdfTable_[1] - cdfTable_[0];

    // Find the index of the lower bound of the interval
    label index = static_cast<label>(std::floor(x / stepSize));

    // Obtain theta for injection (Linear interpolation)
    double theta = 0.0;
    double slope = (thetaTable_[index + 1] - thetaTable_[index]) / (cdfTable_[index + 1] - cdfTable_[index]);
    theta = thetaTable_[index] + (x - cdfTable_[index]) * slope;
    return theta;
}



// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::FlatFanNozzle<CloudType>::FlatFanNozzle
(
    const dictionary& dict,
    CloudType& owner,
    const word& modelName
)
:
    InjectionModel<CloudType>(dict, owner, modelName, typeName),
    injectionMethod_
    (
        injectionMethodNames.get("injectionMethod", this->coeffDict())
    ),
    flowType_(flowTypeNames.get("flowType", this->coeffDict())),
    distributionType_
    (
        distributionTypeNames.get("distributionType", this->coeffDict())
    ),
    outerDiameter_(this->coeffDict().getScalar("outerDiameter")),
    innerDiameter_(this->coeffDict().getScalar("innerDiameter")),
    rhoG_(this->coeffDict().getScalar("rhoG")),
    rhoL_(this->coeffDict().getScalar("rhoL")),
    sigmaG_(this->coeffDict().getScalar("sigmaG")),
    duration_(this->coeffDict().getScalar("duration")),
    positionVsTime_(nullptr),
    position_(Zero),
    positionArc_(Zero),
    injectorCell_(-1),
    tetFacei_(-1),
    tetPti_(-1),
    directionVsTime_(nullptr),
    direction_(Zero),
    fanDirection_(Zero),
    randThetaFan_(0.0),
    randThetaFanDispersion_(0.0),
    randThetaFanDispersion2_(0.0),
    taperedCSVfile
    (
        this->coeffDict().lookupOrDefault
        (
            "taperedCSVfile",
            fileName("")
        )
    ),
    omegaPtr_
    (
        Function1<scalar>::NewIfPresent
        (
            "omega",
            this->coeffDict(),
            &owner.mesh()
        )
    ),
    parcelsPerSecond_(this->coeffDict().getScalar("parcelsPerSecond")),
    flowRateProfile_
    (
        Function1<scalar>::New
        (
            "flowRateProfile",
            this->coeffDict(),
            &owner.mesh()
        )
    ),
    thetaInner_
    (
        Function1<scalar>::New
        (
            "thetaInner",
            this->coeffDict(),
            &owner.mesh()
        )
    ),
    thetaOuter_
    (
        Function1<scalar>::New
        (
            "thetaOuter",
            this->coeffDict(),
            &owner.mesh()
        )
    ),
    thetaFanDispersion_
    (
        Function1<scalar>::New
        (
            "thetaFanDispersion",
            this->coeffDict(),
            &owner.mesh()
        )
    ),
    sizeDistribution_
    (
        distributionModel::New
        (
            this->coeffDict().subDict("sizeDistribution"),
            owner.rndGen()
        )
    ),
    t0_(this->template getModelProperty<scalar>("t0")),
    nInjectors_
    (
        this->coeffDict().template getOrDefault<scalar>("nInjectors", 1)
    ),
    Uinjector_(Zero),
    initialInjectorDir_
    (
        this->coeffDict().template getOrDefault<vector>
        (
            "initialInjectorDir",
            Zero
        )
    ),
    tanVec1_(Zero),
    tanVec2_(Zero),
    normal_(Zero),
    virtualOrigin_(Zero),
    UMag_(0.0),
    Cd_(nullptr),
    Pinj_(nullptr)
{
    if (innerDiameter_ >= outerDiameter_)
    {
        FatalErrorInFunction
            << "Inner diameter must be less than the outer diameter:" << nl
            << "    innerDiameter: " << innerDiameter_ << nl
            << "    outerDiameter: " << outerDiameter_
            << exit(FatalError);
    }

    if (nInjectors_ < SMALL)
    {
        FatalIOErrorInFunction(this->coeffDict())
            << "Number of injectors in angular-segmented disc "
            << "must be positive" << nl
            << "    nInjectors: " << nInjectors_ << nl
            << exit(FatalIOError);
    }

    // Convert from user time to reduce the number of time conversion calls
    const Time& time = owner.db().time();
    duration_ = time.userTimeToTime(duration_);
    flowRateProfile_->userTimeToTime(time);
    thetaInner_->userTimeToTime(time);
    thetaOuter_->userTimeToTime(time);
    thetaFanDispersion_->userTimeToTime(time);
    if (omegaPtr_)
    {
        omegaPtr_->userTimeToTime(time);
    }

    setInjectionGeometry();

    setFlowType();

    // Read the tapered distribution CSV file if provided
    if (!taperedCSVfile.empty())
    {
        std::ifstream csvFile(taperedCSVfile.c_str());
        if (!csvFile.is_open())
        {
            FatalErrorInFunction
                << "Failed to open tapered distribution CSV file: "
                << taperedCSVfile
                << exit(FatalError);
        }
        std::string line;
        while (std::getline(csvFile, line)) {
            std::stringstream ss(line);
            std::string token;
            std::vector<scalar> data;
            while (std::getline(ss, token, ',')) {
                double value = std::stod(token);
                data.emplace_back(value);
                }
            cdfTable_.append(data[0]);
            thetaTable_.append(data[1]);
            }
            csvFile.close();
    }



    // Set total volume to inject
    this->volumeTotal_ = flowRateProfile_->integrate(0.0, duration_);

    updateMesh();
}


template<class CloudType>
Foam::FlatFanNozzle<CloudType>::FlatFanNozzle
(
    const FlatFanNozzle<CloudType>& im
)
:
    InjectionModel<CloudType>(im),
    injectionMethod_(im.injectionMethod_),
    flowType_(im.flowType_),
    distributionType_(im.distributionType_),
    outerDiameter_(im.outerDiameter_),
    innerDiameter_(im.innerDiameter_),
    rhoG_(im.rhoG_),
    rhoL_(im.rhoL_),
    sigmaG_(im.sigmaG_),
    duration_(im.duration_),
    positionVsTime_(im.positionVsTime_.clone()),
    position_(im.position_),
    positionArc_(im.positionArc_),
    injectorCell_(im.injectorCell_),
    tetFacei_(im.tetFacei_),
    tetPti_(im.tetPti_),
    directionVsTime_(im.directionVsTime_.clone()),
    direction_(im.direction_),
    fanDirection_(im.fanDirection_),
    randThetaFan_(im.randThetaFan_),
    randThetaFanDispersion_(im.randThetaFanDispersion_),
    randThetaFanDispersion2_(im.randThetaFanDispersion2_),
    taperedCSVfile(im.taperedCSVfile),
    omegaPtr_(im.omegaPtr_.clone()),
    parcelsPerSecond_(im.parcelsPerSecond_),
    flowRateProfile_(im.flowRateProfile_.clone()),
    thetaInner_(im.thetaInner_.clone()),
    thetaOuter_(im.thetaOuter_.clone()),
    thetaFanDispersion_(im.thetaFanDispersion_.clone()),
    sizeDistribution_(im.sizeDistribution_.clone()),
    t0_(im.t0_),
    nInjectors_(im.nInjectors_),
    Uinjector_(im.Uinjector_),
    initialInjectorDir_(im.initialInjectorDir_),
    tanVec1_(im.tanVec1_),
    tanVec2_(im.tanVec2_),
    normal_(im.normal_),
    virtualOrigin_(im.virtualOrigin_),
    UMag_(im.UMag_),
    Cd_(im.Cd_.clone()),
    Pinj_(im.Pinj_.clone())
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
void Foam::FlatFanNozzle<CloudType>::updateMesh()
{
    // Set/cache the injector cell info for static methods
    if (positionVsTime_->constant())
    {
        position_ = positionVsTime_->value(0);

        this->findCellAtPosition
        (
            injectorCell_,
            tetFacei_,
            tetPti_,
            position_
        );
    }
}


template<class CloudType>
Foam::scalar Foam::FlatFanNozzle<CloudType>::timeEnd() const
{
    return this->SOI_ + duration_;
}


template<class CloudType>
Foam::label Foam::FlatFanNozzle<CloudType>::parcelsToInject
(
    const scalar time0,
    const scalar time1
)
{
    if ((time0 >= 0.0) && (time0 < duration_))
    {
        return floor((time1 - time0)*parcelsPerSecond_);
    }

    return 0;
}

template<class CloudType>
Foam::scalar Foam::FlatFanNozzle<CloudType>::rationalApproximation(scalar t) {
    static const scalar c[] = {2.515517, 0.802853, 0.010328};
    static const scalar d[] = {1.432788, 0.189269, 0.001308};
    
    return t - ((c[2] * t + c[1]) * t + c[0]) / 
               (((d[2] * t + d[1]) * t + d[0]) * t + 1.0);
}

template<class CloudType>
Foam::scalar Foam::FlatFanNozzle<CloudType>::normalCDFinverse(scalar p) {

    p = std::clamp(p, 1e-6, 1.0 - 1e-6);

    if (p < 0.5) {
        return -rationalApproximation(std::sqrt(-2.0 * std::log(p)));
    } else {
        return rationalApproximation(std::sqrt(-2.0 * std::log(1.0 - p)));
    }
}


template<class CloudType>
Foam::scalar Foam::FlatFanNozzle<CloudType>::volumeToInject
(
    const scalar time0,
    const scalar time1
)
{
    if ((time0 >= 0.0) && (time0 < duration_))
    {
        return flowRateProfile_->integrate(time0, time1);
    }

    return 0.0;
}


template<class CloudType>
void Foam::FlatFanNozzle<CloudType>::setPositionAndCell
(
    const label parcelI,
    const label nParcels,
    const scalar time,
    vector& position,
    label& cellOwner,
    label& tetFacei,
    label& tetPti
)
{
    Random& rndGen = this->owner().rndGen();
    const scalar t = time - this->SOI_;

    if (!directionVsTime_->constant())
    {
        direction_ = directionVsTime_->value(t);
        direction_.normalise();

        // Determine direction vectors tangential to direction
        vector tangent = Zero;
        scalar magTangent = 0.0;

        while(magTangent < SMALL)
        {
            vector v = rndGen.globalSample01<vector>();

            tangent = v - (v & direction_)*direction_;
            magTangent = mag(tangent);
        }

        tanVec1_ = tangent/magTangent;
        tanVec2_ = direction_^tanVec1_;
    }

    scalar beta = mathematical::twoPi*rndGen.globalSample01<scalar>();
    normal_ = tanVec1_*cos(beta) + tanVec2_*sin(beta);
    

    switch (distributionType_)
    {
        // Deterministic approaches for uniform and tapered distributions
        case distributionType::dtUniform:
        {
            static int i;
            static constexpr label fanSamples = 1000;
            scalar thetaMax = thetaOuter_->value(t);

            label id = i % fanSamples;

            scalar u = std::fmod(id*0.6180339887498949, 1.0);

            randThetaFan_ =
                (-1.0 + 2.0*u) * thetaMax;
            i = i + 1;
            break;
        }
        case distributionType::dtTapered:
        {
            if (taperedCSVfile.empty())
            {
                FatalErrorInFunction
                    << "Tapered distribution selected, but no CSV file provided."
                    << exit(FatalError);
            }

            // Tapered distribution
            scalar thetaMax = thetaOuter_->value(t);

            // Inverse transform sampling method to sample from the tapered distribution
            static int i;
            static constexpr label fanSamples = 1000;

            label id = i % fanSamples;

            scalar u = std::fmod((id + 0.5)*0.6180339887498949, 1.0);
            scalar u2 =std::fmod((id + 0.5)*0.7548776662466927,1.0);
            randThetaFan_ = interpolateCDFInverse(u) * thetaMax;
            scalar edgeFactor = sqrt(max(0.0, 1.0 - sqr(randThetaFan_/thetaMax)));
            randThetaFanDispersion2_ = edgeFactor* (-1 + 2 * u2) * thetaFanDispersion_->value(t);
            i = i + 1;
            break;
        }
        // Defaults to randomized uniform distribution if an unrecognized distribution type is provided
        default:
        {
            // Random
            randThetaFan_ =(-1 + rndGen.globalSample01<scalar>() * 2) * thetaOuter_->value(t);
            randThetaFanDispersion2_ = (-1 + rndGen.globalSample01<scalar>() * 2) * thetaFanDispersion_->value(t);
            break;

        }
    }


    switch (injectionMethod_)
    {
        case injectionMethod::imPoint:
        {
            if (positionVsTime_->constant())
            {
                position = position_;
                cellOwner = injectorCell_;
                tetFacei = tetFacei_;
                tetPti = tetPti_;
            }
            else
            {
                position = positionVsTime_->value(t);

                // Estimate the moving injector velocity
                const vector position0(positionVsTime_->value(t0_));
                const scalar dt = t - t0_;
                if (dt > 0)
                {
                    Uinjector_ = (position - position0)/dt;
                }

                this->findCellAtPosition
                (
                    cellOwner,
                    tetFacei,
                    tetPti,
                    position
                );
            }
            break;
        }
        case injectionMethod::imArc:
        {
            if (flowType_ != flowType::ftPressureDrivenVelocity)
            {
                FatalErrorInFunction
                    << "Injection method 'arc' is only compatible with "
                    << "flow type 'pressureDrivenVelocity'"
                    << exit(FatalError);
            }

            if (!positionVsTime_->constant())
            {
                virtualOrigin_ = positionVsTime_->value(t) - (outerDiameter_ / (2.0 * tan(degToRad(thetaOuter_->value(t))))) * direction_;

            }

            // Compute the break-up length (flat sheet) Fraser et al. (1962)
            scalar massflowRate = this->massTotal()*flowRateProfile_->value(t)/this->volumeTotal();
            scalar pAmbient = this->owner().pAmbient();
            
            scalar UMag = ::sqrt(2.0*(Pinj_->value(t) - pAmbient)/rhoL_)* Cd_->value(t);
            scalar thickness_sheet_nozzle = massflowRate/(rhoL_*UMag*outerDiameter_*cos(degToRad(thetaOuter_->value(t))));
            scalar k = thickness_sheet_nozzle * outerDiameter_ / (2.0 *sin(degToRad(thetaOuter_->value(t))));
            scalar critical_thickness = pow((1.0 / (2.0 * 12.0*12.0)), 1.0/3.0) * pow(k * k * rhoG_ * rhoG_ * UMag * UMag / (rhoL_ * sigmaG_), 1.0/3.0);
            scalar break_up_length = k / critical_thickness;
            position = virtualOrigin_ + mag((break_up_length * direction_)) * (cos(degToRad(randThetaFan_)) * direction_ + sin(degToRad(randThetaFan_)) * fanDirection_);
            positionArc_ = virtualOrigin_ + mag((break_up_length * direction_)) * (cos(degToRad(randThetaFan_)) * direction_ + sin(degToRad(randThetaFan_)) * fanDirection_);

            // Estimate the moving injector velocity
            const vector position0(positionVsTime_->value(t0_));
            const scalar dt = t - t0_;
            if (dt > 0)
            {
                Uinjector_ = (positionVsTime_->value(t) - position0)/dt;
            }

            this->findCellAtPosition
            (
                cellOwner,
                tetFacei,
                tetPti,
                position
            );
            break;
        }
        case injectionMethod::imDisc:
        {
            scalar frac = rndGen.globalSample01<scalar>();
            scalar dr = outerDiameter_ - innerDiameter_;
            scalar r = 0.5*(innerDiameter_ + frac*dr);

            position = positionVsTime_->value(t) + r*normal_;

            // Estimate the moving injector velocity
            const vector position0(positionVsTime_->value(t0_) + r*normal_);
            const scalar dt = t - t0_;
            if (dt > 0)
            {
                Uinjector_ = (position - position0)/dt;
            }

            this->findCellAtPosition
            (
                cellOwner,
                tetFacei,
                tetPti,
                position
            );
            break;
        }
        case injectionMethod::imDiscSegments:
        {
            // Calculate the uniform angular increment in radians
            const scalar angleIncrement = mathematical::twoPi/nInjectors_;

            // Randomly set the index of injector angles
            const label injectorIndex =
                rndGen.globalPosition<label>(0, nInjectors_ - 1);

            // Calculate the angle for the current injection
            const scalar angle = injectorIndex*angleIncrement;

            // Calculate the rotation tensor around an axis by an angle
            const tensor R
            (
                coordinateRotations::axisAngle::rotation
                (
                    direction_,
                    angle,
                    false  // radians
                )
            );

            // Compute a random radius between innerDiameter_ and outerDiameter_
            const scalar fraction = rndGen.globalSample01<scalar>();
            const scalar dr = outerDiameter_ - innerDiameter_;
            const scalar radius = 0.5*(innerDiameter_ + fraction*dr);

            // Rotate the initial direction to get the normal direction
            // for this injector
            normal_ = R & initialInjectorDir_;

            // Compute the particle's injection position
            const vector radialOffset(radius*normal_);
            position = positionVsTime_->value(t) + radialOffset;

            // Estimate the injector velocity if time has advanced
            const scalar dt = t - t0_;
            if (dt > 0)
            {
                const vector position0
                (
                    positionVsTime_->value(t0_) + radialOffset
                );
                Uinjector_ = (position - position0)/dt;
            }

            this->findCellAtPosition
            (
                cellOwner,
                tetFacei,
                tetPti,
                position
            );
            break;
        }
        default:
        {
            FatalErrorInFunction
                << "Unhandled injection method "
                << injectionMethodNames[injectionMethod_]
                << exit(FatalError);
        }
    }

    // Update the previous time step
    t0_ = t;
}


template<class CloudType>
void Foam::FlatFanNozzle<CloudType>::setProperties
(
    const label parcelI,
    const label,
    const scalar time,
    typename CloudType::parcelType& parcel
)
{

    // Set particle velocity
     scalar t = time - this->SOI_;

    // Normalize the direction vector
    vector dir0 = cos(degToRad(randThetaFan_)) * direction_ 
              + sin(degToRad(randThetaFan_)) * fanDirection_;

    vector dispersion_vec = direction_ ^ fanDirection_;
    dispersion_vec /= mag(dispersion_vec);

    // Direction vector with random dispersion angles applied
    vector dirVec = dir0
    + tan(degToRad(randThetaFanDispersion2_))  * dispersion_vec;

    dirVec.normalise();

    switch (flowType_)
    {
        case flowType::ftConstantVelocity:
        {
            parcel.U() = UMag_*dirVec + Uinjector_;
            break;
        }
        case flowType::ftPressureDrivenVelocity:
        {
            scalar pAmbient = this->owner().pAmbient();
            scalar rho = parcel.rho();
            scalar UMag = ::sqrt(2.0*(Pinj_->value(t) - pAmbient)/rho) * Cd_->value(t);
            parcel.U() = UMag*dirVec + Uinjector_;
            break;
        }
        case flowType::ftFlowRateAndDischarge:
        {
            scalar Ao = 0.25*mathematical::pi*outerDiameter_*outerDiameter_;
            scalar Ai = 0.25*mathematical::pi*innerDiameter_*innerDiameter_;
            scalar massFlowRate =
                this->massTotal()
               *flowRateProfile_->value(t)
               /this->volumeTotal();

            scalar Umag = massFlowRate/(parcel.rho()*Cd_->value(t)*(Ao - Ai));
            parcel.U() = Umag*dirVec + Uinjector_;
            break;
        }
        default:
        {
            FatalErrorInFunction
                << "Unhandled injection method "
                << flowTypeNames[flowType_]
                << exit(FatalError);
        }
    }


    if (omegaPtr_)
    {
        const scalar omega = omegaPtr_->value(t);

        const vector p0(parcel.position() - positionVsTime_->value(t));
        const vector r(p0 - (p0 & direction_)*direction_);
        const scalar rMag = mag(r);

        const vector d = normalised(normal_ ^ dirVec);

        parcel.U() += omega*rMag*d;
    }
    const word modelType(this->coeffDict().subDict("sizeDistribution").lookup("type"));
    
    if (modelType == "massRosinRammler" || modelType == "RosinRammler")
        {

            // Rosin-Rammler

            // // 1. Look up primary distribution variables from subdict
            // scalar lambda(readScalar(this->coeffDict().subDict("sizeDistribution").subDict(modelType + "Distribution").lookup("d")));
            // scalar n(readScalar(this->coeffDict().subDict("sizeDistribution").subDict(modelType + "Distribution").lookup("n")));
            // scalar minValue(readScalar(this->coeffDict().subDict("sizeDistribution").subDict(modelType + "Distribution").lookup("minValue")));
            // scalar maxValue(readScalar(this->coeffDict().subDict("sizeDistribution").subDict(modelType + "Distribution").lookup("maxValue")));

            // const scalar a = scalar(3)/n + scalar(1);
            // const scalar cdfA = Foam::Math::incGamma_P(a, Foam::pow(minValue/lambda, n));
            // const scalar cdfB = Foam::Math::incGamma_P(a, Foam::pow(maxValue/lambda, n));

            // static int k;
            // static constexpr label fanSamples = 150;
            // label id_d = k % fanSamples;

            // scalar sequenceValue = std::fmod((id_d + 0.5)*0.5698402909980532, 1.0);
            // sequenceValue = std::clamp(sequenceValue, 1e-6, 1.0 - 1e-6);

            // // 5. Scale the sequence value between the physical mass distribution limits
            // // This acts as the mass-bounded probability input
            // scalar u = cdfA + sequenceValue * (cdfB - cdfA);

            // // 6. Apply Inverse CDF matching OpenFOAM's massRosinRammler exactly
            // // Use a loop to prevent isolated NaN errors from breaking execution
            // scalar sampledD = 0;
            // do
            // {
            //     const scalar x = Foam::Math::invIncGamma(a, u);
            //     sampledD = lambda * Foam::pow(x, scalar(1)/n);
                
            //     // Safety check fallback: if it ever hits a NaN boundary, tweak u minutely
            //     if (std::isnan(sampledD))
            //     {
            //         u = std::clamp(u * 1.0001, cdfA, cdfB);
            //     }
            // } while (std::isnan(sampledD));

            // // Assign diameter to parcel
            // parcel.d() = sampledD;
            // k = k + 1;


            // Log-normal (Mass-Based & Bounded)

            scalar lambda(readScalar(this->coeffDict().subDict("sizeDistribution").subDict(modelType + "Distribution").lookup("d")));
            scalar theta(readScalar(this->coeffDict().subDict("sizeDistribution").subDict(modelType + "Distribution").lookup("theta")));
            scalar minValue(readScalar(this->coeffDict().subDict("sizeDistribution").subDict(modelType + "Distribution").lookup("minValue")));
            scalar maxValue(readScalar(this->coeffDict().subDict("sizeDistribution").subDict(modelType + "Distribution").lookup("maxValue")));

            // 2. Convert number-median (lambda) to mass-median diameter (Hatch-Choate)
            scalar lambdaMass = lambda * Foam::exp(3.0 * Foam::sqr(theta));

            // 3. Compute CDF values at physical boundaries using standard normal CDF
            // z = (ln(d) - ln(lambdaMass)) / theta
            scalar zMin = (Foam::log(minValue) - Foam::log(lambdaMass)) / theta;
            scalar zMax = (Foam::log(maxValue) - Foam::log(lambdaMass)) / theta;

            // OpenFOAM standard normal CDF calculation helper: 0.5 * erfc(-z / sqrt(2))
            scalar cdfA = 0.5 * Foam::erfc(-zMin / Foam::sqrt(2.0));
            scalar cdfB = 0.5 * Foam::erfc(-zMax / Foam::sqrt(2.0));

            // 4. Deterministic repeating sequence logic
            static int k;
            static constexpr label fanSamples = 1000;
            label id_d = k % fanSamples;

            scalar sequenceValue = std::fmod((id_d + 0.5)*0.5698402909980532, 1.0);
            sequenceValue = std::clamp(sequenceValue, 1e-6, 1.0 - 1e-6);
            // 5. Scale the sequence value between the physical mass distribution limits
            scalar u = cdfA + sequenceValue * (cdfB - cdfA);
            u = std::clamp(u, 1e-6, 1.0 - 1e-6); // safeguard mapping limits

            // Random& rndGen = this->owner().rndGen();
            // scalar u = rndGen.position<scalar>(cdfA, cdfB);

            // 6. Apply Inverse CDF using your custom rational approximation function
            scalar zSample = normalCDFinverse(u);
            scalar sampleD = lambdaMass * Foam::exp(theta * zSample);

            // 7. Enforce truncation bounds safely and assign diameter to parcel
            parcel.d() = sampleD;
            k = k + 1;

        }
        else
        {
            // Set particle diameter using the provided size distribution model
            parcel.d() = sizeDistribution_->sample();
        }

}


template<class CloudType>
bool Foam::FlatFanNozzle<CloudType>::fullyDescribed() const
{
    return false;
}


template<class CloudType>
bool Foam::FlatFanNozzle<CloudType>::validInjection(const label)
{
    return true;
}


template<class CloudType>
void Foam::FlatFanNozzle<CloudType>::info()
{
    InjectionModel<CloudType>::info();

    if (this->writeTime())
    {
        this->setModelProperty("t0", t0_);
    }
}


// ************************************************************************* //
