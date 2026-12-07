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

using namespace Foam::constant;
using namespace Foam::constant::mathematical;

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


inline const Foam::word& Foam::dsmcCloud::cloudName() const
{
    return cloudName_;
}


inline const Foam::dynamicFvMesh& Foam::dsmcCloud::mesh() const
{
    return mesh_;
}


inline const Foam::IOdictionary& Foam::dsmcCloud::particleProperties() const
{
    return particleProperties_;
}


inline const Foam::dictionary& Foam::dsmcCloud::controlDict() const
{
    return controlDict_;
}


inline const Foam::List<Foam::word>& Foam::dsmcCloud::typeIdList() const
{
    return typeIdList_;
}


inline Foam::scalar Foam::dsmcCloud::nParticle() const
{
    return coordSystem().nParticlesOrg();
}


inline const Foam::volScalarField& Foam::dsmcCloud::nParticles() const
{
    return coordSystem().nParticles();
}


inline Foam::scalar Foam::dsmcCloud::nParticles(const label celli) const
{
    return coordSystem().nParticles(celli);
}


inline Foam::scalar Foam::dsmcCloud::nParticles
(
    const label patchi,
    const label facei
) const
{
    return coordSystem().nParticles(patchi, facei);
}


inline const Foam::scalarField& Foam::dsmcCloud::deltaTField() const
{
    return coordSystem().dtModel().deltaTField();
}


inline Foam::scalar Foam::dsmcCloud::deltaTValue(const label celli) const
{
    return coordSystem().dtModel().deltaTValue(celli);
}


inline bool Foam::dsmcCloud::uniformDeltaT() const
{
    return uniformDeltaT_;
}


inline Foam::label Foam::dsmcCloud::nTerminalOutputs() const
{
    return nTerminalOutputs_;
}


inline const Foam::DynamicList<Foam::DynamicList<Foam::dsmcParcel*>>&
Foam::dsmcCloud::cellOccupancy() const
{
    if (!cellOccupancyMaterialized_)
    {
        const_cast<dsmcCloud&>(*this).materializeCellOccupancy();
    }

    return cellOccupancy_;
}


inline Foam::volScalarField& Foam::dsmcCloud::sigmaTcRMax()
{
    return sigmaTcRMax_;
}


inline Foam::scalar& Foam::dsmcCloud::collisionRemainder(const label cellI)
{
    if (!collisionRemainderOwned_)
    {
        return collisionSelectionRemainder_[cellI];
    }

    const label i = ownedCellIndex_.index(cellI);

    if (i < 0)
    {
        FatalErrorInFunction
            << "collision remainder requested for cell " << cellI
            << " which this rank does not own (cloudOwnedCollisionArrays)"
            << exit(FatalError);
    }

    return collisionSelectionRemainder_[i];
}


inline const Foam::List<Foam::dsmcParcel::constantProperties>&
Foam::dsmcCloud::constProps() const
{
    return constProps_;
}


inline const Foam::dsmcParcel::constantProperties& Foam::dsmcCloud::constProps
(
    label typeId
) const
{
    if (typeId < 0 || typeId >= constProps_.size())
    {
        FatalErrorIn("Foam::dsmcCloud::constProps(label typeId)")
            << "constantProperties for requested typeId index "
            << typeId << " do not exist" << nl
            << abort(FatalError);
    }

    return constProps_[typeId];
}


inline Foam::Random& Foam::dsmcCloud::rndGen()
{
    return rndGen_;
}


inline const Foam::BinaryCollisionModel& Foam::dsmcCloud::binaryCollision() const
{
    return binaryCollisionModel_;
}


inline Foam::BinaryCollisionModel& Foam::dsmcCloud::binaryCollision()
{
    return binaryCollisionModel_();
}


inline const Foam::dsmcBoundaries& Foam::dsmcCloud::boundaries() const
{
    return  boundaries_;
}


inline Foam::dsmcBoundaries& Foam::dsmcCloud::boundaries()
{
    return  boundaries_;
}


inline const Foam::dsmcFieldProperties& Foam::dsmcCloud::fields() const
{
    return fields_;
}


inline Foam::dsmcFieldProperties& Foam::dsmcCloud::fields()
{
    return fields_;
}


inline const Foam::dsmcControllers& Foam::dsmcCloud::controllers() const
{
    return controllers_;
}


inline Foam::dsmcControllers& Foam::dsmcCloud::controllers()
{
    return controllers_;
}


inline const Foam::dsmcDynamicLoadBalancing& Foam::dsmcCloud::dynamicLoadBalancing() const
{
    return dynamicLoadBalancing_;
}


inline Foam::dsmcDynamicLoadBalancing& Foam::dsmcCloud::dynamicLoadBalancing()
{
    return dynamicLoadBalancing_;
}


inline bool Foam::dsmcCloud::replicatedMeshActive() const
{
    return replicatedMesh_.valid() && replicatedMesh_->active();
}


inline bool Foam::dsmcCloud::ownsCellForInjection(const label cellI) const
{
    if
    (
        replicatedMeshActive()
     && cellI >= 0
     && cellI < replicatedMesh_->cellOwner().size()
    )
    {
        return replicatedMesh_->cellOwner()[cellI] == replicatedMesh_->myRank();
    }

    return true;
}


inline bool Foam::dsmcCloud::isOutputRank() const
{
    if (Pstream::parRun())
    {
        return Pstream::master();
    }

    if (replicatedMesh_.valid())
    {
        return replicatedMesh_->myRank() == 0;
    }

    return true;
}


inline const Foam::dsmcReplicatedMesh& Foam::dsmcCloud::replicatedMesh() const
{
    return replicatedMesh_();
}


inline Foam::dsmcReplicatedMesh& Foam::dsmcCloud::replicatedMeshRef()
{
    return replicatedMesh_();
}


inline const Foam::dsmcCoordinateSystem& Foam::dsmcCloud::coordSystem() const
{
    return dsmcCoordinateSystem_;
}


inline Foam::dsmcCoordinateSystem& Foam::dsmcCloud::coordSystem()
{
    return dsmcCoordinateSystem_();
}


inline const Foam::porousMeasurements&
Foam::dsmcCloud::porousMeas() const
{
    return porousMeasurements_;
}


inline Foam::porousMeasurements& Foam::dsmcCloud::porousMeas()
{
    return porousMeasurements_();
}


inline const Foam::dsmcFaceTracker& Foam::dsmcCloud::tracker() const
{
    return trackingInfo_;
}


inline Foam::dsmcFaceTracker& Foam::dsmcCloud::tracker()
{
    return trackingInfo_;
}


inline const Foam::dsmcReactions& Foam::dsmcCloud::reactions() const
{
    return reactions_;
}


inline Foam::dsmcReactions& Foam::dsmcCloud::reactions()
{
    return reactions_;
}


inline Foam::scalarList Foam::dsmcCloud::infoMeasurements()
{
    scalarList infoMeasurements(7, 0.0);

    #ifdef _OPENMP
    if
    (
        openmpEnabled_
     && ompNumThreads_ > 1
     && hasOccupancyOrderedParcels()
     && occupancyOrderedParcels_.size() == this->size()
    )
    {
        const List<dsmcParcel*>& parcels = occupancyOrderedParcels();
        const bool useCellBlocks =
            occupancyCellOffsets_.size() == mesh_.nCells() + 1
         && occupancyCellOffsets_.last() == parcels.size();
        List<scalarList> threadMeasurements(ompNumThreads_);

        forAll(threadMeasurements, threadI)
        {
            threadMeasurements[threadI].setSize(7, 0.0);
        }

        #pragma omp parallel num_threads(ompNumThreads_)
        {
            const label threadI = omp_get_thread_num();
            scalarList& localMeasurements = threadMeasurements[threadI];

            if (useCellBlocks)
            {
                #pragma omp for schedule(static)
                for (label cellI = 0; cellI < mesh_.nCells(); ++cellI)
                {
                    const scalar nParticles = this->nParticles(cellI);
                    const label begin = occupancyCellOffsets_[cellI];
                    const label end = occupancyCellOffsets_[cellI + 1];

                    for (label parcelI = begin; parcelI < end; ++parcelI)
                    {
                        const dsmcParcel& p = *parcels[parcelI];

                        const dsmcParcel::constantProperties& cP =
                            constProps(p.typeId());

                        localMeasurements[0] += cP.mass()*nParticles;
                        localMeasurements[1] +=
                            0.5*cP.mass()*(p.U() & p.U())*nParticles;
                        localMeasurements[2] += p.ERot()*nParticles;
                        localMeasurements[3] +=
                            cP.eVib_tot(p.vibLevel())*nParticles;
                        localMeasurements[4] +=
                            cP.electronicEnergyList()[p.ELevel()]
                           *nParticles;

                        if (p.isStuck())
                        {
                            localMeasurements[5] += nParticles;
                        }
                        else
                        {
                            localMeasurements[6] += nParticles;
                        }
                    }
                }
            }
            else
            {
                const label begin = label
                (
                    (
                        static_cast<long long>(threadI)
                      * static_cast<long long>(parcels.size())
                    )
                  / static_cast<long long>(ompNumThreads_)
                );
                const label end = label
                (
                    (
                        static_cast<long long>(threadI + 1)
                      * static_cast<long long>(parcels.size())
                    )
                  / static_cast<long long>(ompNumThreads_)
                );

                for (label parcelI = begin; parcelI < end; ++parcelI)
                {
                    const dsmcParcel& p = *parcels[parcelI];

                    const dsmcParcel::constantProperties& cP =
                        constProps(p.typeId());

                    const scalar nParticles = this->nParticles(p.cell());

                    localMeasurements[0] += cP.mass()*nParticles;
                    localMeasurements[1] +=
                        0.5*cP.mass()*(p.U() & p.U())*nParticles;
                    localMeasurements[2] += p.ERot()*nParticles;
                    localMeasurements[3] +=
                        cP.eVib_tot(p.vibLevel())*nParticles;
                    localMeasurements[4] +=
                        cP.electronicEnergyList()[p.ELevel()]*nParticles;

                    if (p.isStuck())
                    {
                        localMeasurements[5] += nParticles;
                    }
                    else
                    {
                        localMeasurements[6] += nParticles;
                    }
                }
            }
        }

        forAll(threadMeasurements, threadI)
        {
            const scalarList& localMeasurements = threadMeasurements[threadI];

            forAll(infoMeasurements, measurementI)
            {
                infoMeasurements[measurementI] +=
                    localMeasurements[measurementI];
            }
        }

        return infoMeasurements;
    }
    #endif

    forAllIter(dsmcCloud, *this, iter)
    {
        dsmcParcel& p = iter();

        const dsmcParcel::constantProperties& cP = constProps(p.typeId());

        const scalar nParticles = this->nParticles(p.cell());

        infoMeasurements[0] += cP.mass()*nParticles;
        infoMeasurements[1] += 0.5*cP.mass()*(p.U() & p.U())*nParticles;
        infoMeasurements[2] += p.ERot()*nParticles;
        infoMeasurements[3] += cP.eVib_tot(p.vibLevel())*nParticles;
        infoMeasurements[4] += cP.electronicEnergyList()[p.ELevel()]*nParticles;

        if(p.isStuck())
        {
            infoMeasurements[5] += nParticles;
        }
        else
        {
            infoMeasurements[6] += nParticles;
        }
    }

    return infoMeasurements;
}


inline Foam::scalar Foam::dsmcCloud::maxwellianAverageSpeed
(
    const scalar temperature,
    const scalar mass
) const
{
    return 2.0*sqrt(2.0*physicoChemical::k.value()*temperature/(pi*mass));
}


inline Foam::scalarField Foam::dsmcCloud::maxwellianAverageSpeed
(
    const scalarField& temperature,
    const scalar mass
) const
{
    tmp<scalarField> tf(2.0*sqrt(2.0*physicoChemical::k.value()*temperature/(pi*mass)));
    return tf();
}


inline Foam::scalar Foam::dsmcCloud::maxwellianRMSSpeed
(
    const scalar temperature,
    const scalar mass
) const
{
    return sqrt(3.0*physicoChemical::k.value()*temperature/mass);
}


inline Foam::scalarField Foam::dsmcCloud::maxwellianRMSSpeed
(
    const scalarField& temperature,
    const scalar mass
) const
{
    tmp<scalarField> tf(sqrt(3.0*physicoChemical::k.value()*temperature/mass));
    return tf();
}


inline Foam::scalar Foam::dsmcCloud::maxwellianMostProbableSpeed
(
    const scalar temperature,
    const scalar mass
) const
{
    return sqrt(2.0*physicoChemical::k.value()*temperature/mass);
}


inline Foam::scalarField Foam::dsmcCloud::maxwellianMostProbableSpeed
(
    const scalarField& temperature,
    const scalar mass
) const
{
    tmp<scalarField> tf(sqrt(2.0*physicoChemical::k.value()*temperature/mass));
    return tf();
}


inline void Foam::dsmcCloud::clear()
{
    IDLList<dsmcParcel>::clear();
    invalidateParcelTraversalCaches();
    moveOrderedParcels_.clear();
    moveAppendedParcels_.clear();
}


inline Foam::boundaryMeasurements& Foam::dsmcCloud::boundaryFluxMeasurements()
{
    return boundaryMeas_;
}


inline const Foam::boundaryMeasurements&
Foam::dsmcCloud::boundaryFluxMeasurements() const
{
    return boundaryMeas_;
}


inline Foam::cellMeasurements& Foam::dsmcCloud::cellPropMeasurements()
{
    return cellMeas_;
}


inline const Foam::cellMeasurements&
Foam::dsmcCloud::cellPropMeasurements() const
{
    return cellMeas_;
}

// ************************************************************************* //
