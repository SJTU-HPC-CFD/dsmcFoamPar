/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2016-2021 hyStrath
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of hyStrath, a derivative work of OpenFOAM.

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

#include "constants.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

inline Foam::dsmcParcel::constantProperties::constantProperties()
:
    mass_(0),
    d_(0)
{}


inline Foam::dsmcParcel::constantProperties::constantProperties
(
    const dictionary& dict
)
:
    type_(-1),
    mass_(readScalar(dict.lookup("mass"))),
    d_(readScalar(dict.lookup("diameter"))),
    rotationalDegreesOfFreedom_
    (
        dict.lookupOrDefault<scalar>("rotationalDegreesOfFreedom", 0)
    ),
    nVibrationalModes_
    (
        dict.lookupOrDefault<scalar>("nVibrationalModes", 0)
    ),
    vibrationalDegeneracyList_
    (
        dict.lookupOrDefault<labelList>
        (
            "vibrationalDegeneracyList",
            labelList(nVibrationalModes_, 1)
        )
    ),
    omega_(readScalar(dict.lookup("omega"))),
    alpha_(dict.lookupOrDefault<scalar>("alpha", 1.0)),
    thetaV_
    (
        dict.lookupOrDefault<scalarList>
        (
            "characteristicVibrationalTemperature",
            scalarList()
        )
    ),
    thetaD_(dict.lookupOrDefault<scalar>("dissociationTemperature", 0.0)),
    Zref_(dict.lookupOrDefault<scalarList>("Zref", scalarList())),
    TrefZv_
    (
        dict.lookupOrDefault<scalarList>("referenceTempForZref", scalarList())
    ),
    charDissQuantumLevel_(),
    ionisationTemperature_
    (
        dict.lookupOrDefault<scalar>("ionisationTemperature", 1e10)
    ),
    charge_(dict.lookupOrDefault<label>("charge", 0)),
    nElectronicLevels_(dict.lookupOrDefault<label>("nElectronicLevels", 1)),
    electronicEnergyList_
    (
        dict.lookupOrDefault<scalarList>
        (
            "electronicEnergyList",
            scalarList(1, 0.0)
        )
    ),
    electronicDegeneracyList_
    (
        dict.lookupOrDefault<labelList>
        (
            "electronicDegeneracyList",
            labelList(label(1), 1)
        )
    )
{
    if (nVibrationalModes_ < 0)
    {
        FatalIOErrorInFunction(dict) << "Negative nVibrationalModes " << nVibrationalModes_
            << exit(FatalIOError);
    }

    if (thetaV_.size() != nVibrationalModes_)
    {
        FatalErrorIn("dsmcParcel::constantProperties::constantProperties")
            << "Number of characteristic vibrational temperatures is "
            << thetaV_.size() << ", instead of " << nVibrationalModes_ << nl
            << exit(FatalError);
    }

    if (Zref_.size() != nVibrationalModes_)
    {
        FatalErrorIn("dsmcParcel::constantProperties::constantProperties")
            << "Number of reference vibrational relaxation numbers is"
            << Zref_.size() << ", instead of " << nVibrationalModes_ << nl
            << exit(FatalError);
    }

    if (TrefZv_.size() != nVibrationalModes_)
    {
        FatalErrorIn("dsmcParcel::constantProperties::constantProperties")
            << "Number of reference temperature for vibrational relaxation is"
            << TrefZv_.size() << ", instead of " << nVibrationalModes_ << nl
            << exit(FatalError);
    }

    if (electronicDegeneracyList_.size() != nElectronicLevels_)
    {
        FatalErrorIn("dsmcParcel::constantProperties::constantProperties")
            << "Number of degeneracy levels should be "
            << nElectronicLevels_ << ", instead of "
            << electronicDegeneracyList_.size() << nl
            << exit(FatalError);
    }

    if (electronicEnergyList_.size() != nElectronicLevels_)
    {
        FatalErrorIn("dsmcParcel::constantProperties::constantProperties")
            << "Number of electronic energy levels should be "
            << nElectronicLevels_ << ", instead of "
            << electronicEnergyList_.size() << nl
            << exit(FatalError);
    }

    if (charge_ < -1 || charge_ > 1)
    {
        FatalErrorIn("dsmcParcel::constantProperties::constantProperties")
            << "Charge value should be 0 for neutrals, "
            << "1 for ions, or -1 for electrons" << ", instead of "
            << charge_ << nl
            << exit(FatalError);
    }

    charDissQuantumLevel_.setSize(nVibrationalModes_, 0);
    forAll(charDissQuantumLevel_, mode)
    {
        charDissQuantumLevel_[mode] = thetaD_/thetaV_[mode];
    }

    //- Finding the type of the particle
    if (charge_ == -1)
    {
        //- Electron
        type_ = 0;
    }
    else if (charge_ == 1)
    {
        if (nVibrationalModes_ == 0)
        {
            //- Ionised atom
            type_ = 11;
        }
        else if (nVibrationalModes_ == 1)
        {
            //- Ionised diatomic molecule
            type_ = 21;
        }
        else
        {
            //- Ionised polyatomic molecule
            type_ = 31;
        }
    }
    else
    {
        if (nVibrationalModes_ == 0)
        {
            //- Neutral atom
            type_ = 10;
        }
        else if (nVibrationalModes_ == 1)
        {
            //- Neutral diatomic molecule
            type_ = 20;
        }
        else
        {
            //- Neutral polyatomic molecule
            type_ = 30;
        }
    }
}


inline Foam::dsmcParcel::dsmcParcel
(
    const polyMesh& mesh,
    const vector& position,
    const vector& U,
    const scalar RWF,
    const scalar ERot,
    const label ELevel,
    const label cellI,
    const label tetFaceI,
    const label tetPtI,
    const label typeId,
    const label newParcel,
    const label classification,
    const UList<label>& vibLevel
)
:
    particle(mesh, position, cellI, tetFaceI, tetPtI),
    U_(U),
    ERot_(ERot),
    ELevel_(0), typeId_(0), newParcel_(0), classification_(0)
{
    setRWF(RWF);
    setELevel(ELevel);
    setTypeId(typeId);
    setNewParcel(newParcel);
    setClassification(classification);
    setVibLevel(vibLevel);
}


inline Foam::dsmcParcel::dsmcParcel
(
    const polyMesh& mesh,
    const vector& position,
    const label cellI,
    const bool doCellFacePt
)
:
    particle(mesh, position, cellI, doCellFacePt),
    U_(vector::zero),
    ERot_(0.0),
    ELevel_(0),
    typeId_(-1),
    newParcel_(-1),
    classification_(0)
{
}


// * * * * * * * * * constantProperties Member Functions * * * * * * * * * * //

inline Foam::label Foam::dsmcParcel::constantProperties::type() const
{
    return type_;
}


inline Foam::scalar Foam::dsmcParcel::constantProperties::mass() const
{
    return mass_;
}


inline Foam::scalar
Foam::dsmcParcel::constantProperties::d() const
{
    return d_;
}


inline Foam::scalar Foam::dsmcParcel::constantProperties::sigmaT() const
{
    return constant::mathematical::pi*d_*d_;
}


inline Foam::scalar
Foam::dsmcParcel::constantProperties::rotationalDegreesOfFreedom() const
{
    return rotationalDegreesOfFreedom_;
}


inline Foam::label
Foam::dsmcParcel::constantProperties::nVibrationalModes() const
{
    return nVibrationalModes_;
}


inline Foam::label
Foam::dsmcParcel::constantProperties::vibrationalDegeneracy_m
(
    const label mode
) const
{
    return vibrationalDegeneracyList_[mode];
}


inline const Foam::labelList&
Foam::dsmcParcel::constantProperties::vibrationalDegeneracyList() const
{
    return vibrationalDegeneracyList_;
}


inline Foam::scalar Foam::dsmcParcel::constantProperties::omega() const
{
    return omega_;
}


inline Foam::scalar Foam::dsmcParcel::constantProperties::alpha() const
{
    return alpha_;
}


inline Foam::scalar Foam::dsmcParcel::constantProperties::thetaV_m
(
    const label mode
) const
{
    return thetaV_[mode];
}


inline const Foam::scalarList&
Foam::dsmcParcel::constantProperties::thetaV() const
{
    return thetaV_;
}


inline Foam::scalar
Foam::dsmcParcel::constantProperties::thetaD() const
{
    return thetaD_;
}


inline Foam::scalar Foam::dsmcParcel::constantProperties::Zref_m
(
    const label mode
) const
{
    return Zref_[mode];
}


inline const Foam::scalarList&
Foam::dsmcParcel::constantProperties::Zref() const
{
    return Zref_;
}


inline Foam::scalar Foam::dsmcParcel::constantProperties::TrefZv_m
(
    const label mode
) const
{
    return TrefZv_[mode];
}


inline const Foam::scalarList&
Foam::dsmcParcel::constantProperties::TrefZv() const
{
    return TrefZv_;
}


inline Foam::label Foam::dsmcParcel::constantProperties::charDissQuantumLevel_m
(
    const label mode
) const
{
    return charDissQuantumLevel_[mode];
}


inline const Foam::labelList&
Foam::dsmcParcel::constantProperties::charDissQuantumLevel() const
{
    return charDissQuantumLevel_;
}


inline Foam::scalar
Foam::dsmcParcel::constantProperties::eVib_m
(
    const label mode,
    const label vibLevel
) const
{
    return vibLevel*constant::physicoChemical::k.value()*thetaV_m(mode);
     //   *vibrationalDegeneracy_m(mode);
}


inline Foam::scalar
Foam::dsmcParcel::constantProperties::eVib_tot(const UList<label>& vibLevel) const
{
    scalar vibEnergy = 0.0;

    forAll(vibLevel, i)
    {
        vibEnergy += eVib_m(i, vibLevel[i]);
    }

    return vibEnergy;
}


inline Foam::scalarList
Foam::dsmcParcel::constantProperties::eVib(const UList<label>& vibLevel) const
{
    scalarList vibEnergy(nVibrationalModes_, 0.0);

    forAll(vibEnergy, i)
    {
        vibEnergy[i] = eVib_m(i, vibLevel[i]);
    }

    return vibEnergy;
}

inline Foam::scalar
Foam::dsmcParcel::constantProperties::eVib_tot(const VibView& vibLevel) const
{
    scalar vibEnergy = 0.0;

    forAll(vibLevel, i)
    {
        vibEnergy += eVib_m(i, vibLevel[i]);
    }

    return vibEnergy;
}


inline Foam::scalarList
Foam::dsmcParcel::constantProperties::eVib(const VibView& vibLevel) const
{
    scalarList vibEnergy(nVibrationalModes_, 0.0);

    forAll(vibEnergy, i)
    {
        vibEnergy[i] = eVib_m(i, vibLevel[i]);
    }

    return vibEnergy;
}

inline Foam::scalar
Foam::dsmcParcel::constantProperties::ionisationTemperature() const
{
    return ionisationTemperature_;
}


inline Foam::label Foam::dsmcParcel::constantProperties::charge() const
{
    return charge_;
}


inline Foam::label
Foam::dsmcParcel::constantProperties::nElectronicLevels() const
{
    return nElectronicLevels_;
}


inline const Foam::scalarList&
Foam::dsmcParcel::constantProperties::electronicEnergyList() const
{
    return electronicEnergyList_;
}


inline const Foam::labelList&
Foam::dsmcParcel::constantProperties::electronicDegeneracyList() const
{
    return electronicDegeneracyList_;
}


// * * * * * * * * * * dsmcParcel Member Functions  * * * * * * * * * * //

inline Foam::label Foam::dsmcParcel::typeId() const
{
    return typeId_ == INT16_MIN ? cold_->wide[1] : typeId_;
}


inline const Foam::vector& Foam::dsmcParcel::U() const
{
    return U_;
}


inline Foam::scalar Foam::dsmcParcel::RWF() const
{
    return cold_ ? cold_->rwf : 1.0;
}


inline const Foam::scalar& Foam::dsmcParcel::ERot() const
{
    return ERot_;
}


inline Foam::label Foam::dsmcParcel::ELevel() const
{
    return ELevel_ == INT16_MIN ? cold_->wide[0] : ELevel_;
}


inline Foam::label Foam::dsmcParcel::newParcel() const
{
    return newParcel_ == INT16_MIN ? cold_->wide[2] : newParcel_;
}


inline const Foam::dsmcParcel::TrackedParcel& Foam::dsmcParcel::tracked() const
{
    return hasTracked() ? *cold_->tracked : defaultTracked();
}


inline bool Foam::dsmcParcel::isTracked() const
{
    return hasTracked() && cold_->tracked->tracked();
}


inline Foam::label Foam::dsmcParcel::classification() const
{
    return classification_ == INT16_MIN ? cold_->wide[3] : classification_;
}


inline const Foam::dsmcParcel::StuckParcel& Foam::dsmcParcel::stuck() const
{
    return *cold_->stuck;
}


inline bool Foam::dsmcParcel::isStuck() const
{
    if (cold_ && cold_->stuck)
    {
        return true;
    }

    return false;
}


inline bool Foam::dsmcParcel::isFree() const
{
    if (cold_ && cold_->stuck)
    {
        return false;
    }

    return true;
}


inline Foam::label Foam::dsmcParcel::nVibLevels() const
{
    if (vibEscaped()) return cold_->vibOverflow.size();
    label n = 0;
    while (n < 4 && vibInline_[n] != UINT16_MAX) ++n;
    return n;
}

inline Foam::dsmcParcel::VibView Foam::dsmcParcel::vibLevel() const
{
    if (vibEscaped())
        return VibView(nullptr, cold_->vibOverflow.cdata(), cold_->vibOverflow.size());
    return VibView(vibInline_, nullptr, nVibLevels());
}


inline void Foam::dsmcParcel::setTypeId(label value)
{
    setInteger(typeId_, 1, value);
}


inline Foam::vector& Foam::dsmcParcel::U()
{
    return U_;
}


inline void Foam::dsmcParcel::setRWF(const scalar value)
{
    if (value != 1.0)
    {
        ensureCold().rwf = value;
    }
    else if (cold_)
    {
        cold_->rwf = 1.0;
        releaseEmptyCold();
    }
}


inline Foam::scalar& Foam::dsmcParcel::ERot()
{
    return ERot_;
}


inline void Foam::dsmcParcel::setELevel(label value)
{
    setInteger(ELevel_, 0, value);
}


inline void Foam::dsmcParcel::setNewParcel(label value)
{
    setInteger(newParcel_, 2, value);
}


inline Foam::dsmcParcel::TrackedParcel& Foam::dsmcParcel::tracked
(
    const char* callerFile,
    const int callerLine
)
{
    if (!hasTracked())
    {
        trackedNullFatal(callerFile, callerLine);
    }

    return *cold_->tracked;
}


// A1: every setTracked builds the new object first and releases the old one
// afterwards, so an argument may be a reference into the old object
// (e.g. setTracked(true, p.tracked().inPatchId(), ...)).

inline void Foam::dsmcParcel::setTracked()
{
    ColdData& data = ensureCold();
    TrackedParcel* t = new dsmcParcel::TrackedParcel();
    data.tracked.reset(t);
    data.updateExtended();
}


inline void Foam::dsmcParcel::setTracked
(
    const bool& tracked,
    const label& inPatchId,
    const scalar& initialTime,
    const vector& initialPosition
)
{
    ColdData& data = ensureCold();
    TrackedParcel* t = new dsmcParcel::TrackedParcel
        (
            tracked,
            inPatchId,
            initialTime,
            initialPosition
        );
    data.tracked.reset(t);
    data.updateExtended();
}


inline void Foam::dsmcParcel::setTracked
(
    const bool& tracked,
    const label& inPatchId,
    const bool& storePositions,
    const scalar& initialTime,
    const vector& initialPosition
)
{
    ColdData& data = ensureCold();
    TrackedParcel* t = new dsmcParcel::TrackedParcel
        (
            tracked,
            inPatchId,
            storePositions,
            initialTime,
            initialPosition
        );
    data.tracked.reset(t);
    data.updateExtended();
}


inline void Foam::dsmcParcel::setTracked
(
    const bool& tracked,
    const label& inPatchId,
    const scalar& initialTime,
    const Foam::vector& initialPosition,
    const Foam::vector& distanceTravelled
)
{
    ColdData& data = ensureCold();
    TrackedParcel* t = new dsmcParcel::TrackedParcel
        (
            tracked,
            inPatchId,
            initialTime,
            initialPosition,
            distanceTravelled
        );
    data.tracked.reset(t);
    data.updateExtended();
}


inline void Foam::dsmcParcel::setTracked
(
    const bool& tracked,
    const label& inPatchId,
    const bool& storePositions,
    const scalar& initialTime,
    const Foam::vector& initialPosition,
    const Foam::vector& distanceTravelled/*,
    const DynamicList<FixedList<scalar, 4>>& parcelTrajectory*/
)
{
    ColdData& data = ensureCold();
    TrackedParcel* t = new dsmcParcel::TrackedParcel
        (
            tracked,
            inPatchId,
            storePositions,
            initialTime,
            initialPosition,
            distanceTravelled//,
            //parcelTrajectory
        );
    data.tracked.reset(t);
    data.updateExtended();
}


inline void Foam::dsmcParcel::deleteTracked()
{
    if (!hasTracked()) return;
    cold_->tracked.reset();
    cold_->updateExtended();
    releaseEmptyCold();
}


inline void Foam::dsmcParcel::setClassification(label value)
{
    setInteger(classification_, 3, value);
}


inline Foam::dsmcParcel::StuckParcel& Foam::dsmcParcel::stuck()
{
    return *cold_->stuck;
}


inline void Foam::dsmcParcel::setStuck()
{
    ColdData& data = ensureCold();
    data.stuck.reset(new dsmcParcel::StuckParcel());
    data.updateExtended();
}


inline void Foam::dsmcParcel::setStuck
(
    const Foam::scalarField& wallTemperature,
    const Foam::vectorField& wallVectors
)
{
    ColdData& data = ensureCold();
    data.stuck.reset(new dsmcParcel::StuckParcel
        (
            wallTemperature,
            wallVectors
        ));
    data.updateExtended();
}


inline void Foam::dsmcParcel::deleteStuck()
{
    if (!isStuck()) return;
    cold_->stuck.reset();
    cold_->updateExtended();
    releaseEmptyCold();
}


inline void Foam::dsmcParcel::setVibLevel(const UList<label>& levels)
{
    bool escape = levels.size() > 4;
    forAll(levels, i)
    {
        if (levels[i] < 0) vibLevelFatal("negative vibrational level", levels[i]);
        escape |= levels[i] >= UINT16_MAX;
    }
    if (escape)
    {
        labelList copy(levels);
        ColdData& data = ensureCold();
        data.vibOverflow.transfer(copy);
        data.updateExtended();
        vibInline_[0] = vibInline_[2] = vibInline_[3] = UINT16_MAX;
        vibInline_[1] = 0;
    }
    else
    {
        forAll(levels, i) vibInline_[i] = uint16_t(levels[i]);
        std::fill(vibInline_ + levels.size(), vibInline_ + 4, UINT16_MAX);
        if (cold_)
        {
            cold_->vibOverflow.clear();
            cold_->updateExtended();
            releaseEmptyCold();
        }
    }
}

inline void Foam::dsmcParcel::setVibLevelSize(label n, label fill)
{
    if (n < 0 || fill < 0) vibLevelFatal("negative mode count or fill", min(n, fill));
    labelList levels(decodedVibLevels());
    levels.setSize(n, fill);
    setVibLevel(levels);
}
