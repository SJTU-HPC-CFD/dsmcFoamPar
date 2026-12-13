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

Description

\*---------------------------------------------------------------------------*/

#include "dsmcFreeStreamInflowPatch.H"
#include "addToRunTimeSelectionTable.H"
#include "fvc.H"
#include "dsmcConstantTimeStepModel.H"
#include "dsmcNoPorousMediumMeasurements.H"
#include "dsmcCartesian.H"
#include "dsmcAxisymmetric.H"
#include "dsmcSpherical.H"
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <new>
#include <typeinfo>
#include <cstring>
#ifdef _OPENMP
#include <omp.h>
#endif

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

using namespace Foam::constant::mathematical;

namespace Foam
{

defineTypeNameAndDebug(dsmcFreeStreamInflowPatch, 0);

addToRunTimeSelectionTable
(
    dsmcGeneralBoundary, dsmcFreeStreamInflowPatch, dictionary
);


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

// Construct from components
dsmcFreeStreamInflowPatch::dsmcFreeStreamInflowPatch
(
    Time& t,
    const polyMesh& mesh,
    dsmcCloud& cloud,
    const dictionary& dict
)
:
    dsmcGeneralBoundary(t, mesh, cloud, dict),
    propsDict_(dict.subDict(typeName + "Properties")),
    typeIds_(),
    translationalTemperature_(),
    rotationalTemperature_(),
    vibrationalTemperature_(),
    electronicTemperature_(),
    numberDensities_(),
    accumulatedParcelsToInsert_(),
    parallelInflow_(t.controlDict().lookupOrDefault<bool>("openmpParallelInflow", false)),
    batchCommit_(t.controlDict().lookupOrDefault<bool>("openmpInflowBatchCommit", false)),
    bulkAllocate_(t.controlDict().lookupOrDefault<bool>("openmpInflowBulkAllocate", false)),
    profileParallelPhases_(t.controlDict().lookupOrDefault<bool>("profileParallelPhases", false))
{
    writeInTimeDir_ = false;
    writeInCase_ = true;

    setProperties();
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

dsmcFreeStreamInflowPatch::~dsmcFreeStreamInflowPatch()
{}



// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //
void dsmcFreeStreamInflowPatch::initialConfiguration()
{}

void dsmcFreeStreamInflowPatch::calculateProperties()
{

}

bool dsmcFreeStreamInflowPatch::prepareFluxCache()
{
    auto& stats = cloud_.phase4Next();
    const auto& model = cloud_.coordSystem().dtModel();
    if
    (
        !cloud_.replicatedMeshActive()
     || typeid(*this) != typeid(dsmcFreeStreamInflowPatch)
     || mesh_.moving() || mesh_.changing()
     || typeid(model) != typeid(dsmcConstantTimeStepModel)
     || model.existingNParticles() != nullptr
     || mesh_.boundaryMesh()[patchId_].size() != faces_.size()
    )
    {
        fluxValid_ = false;
        ++stats.n2Fallback;
        return false;
    }

    const scalar dt = mesh_.time().deltaTValue();
    const scalar weight = model.constantNParticles();
    const auto& patch = mesh_.boundaryMesh()[patchId_];
    const auto& cells = patch.faceCells();
    const auto& areas = mesh_.faceAreas();
    const auto& meshFaces = mesh_.faces();
    std::uint64_t geometry = 14695981039346656037ULL;
    const auto mix = [&](std::uint64_t value)
    {
        geometry = (geometry ^ value)*1099511628211ULL;
    };
    mix(mesh_.nCells());
    mix(mesh_.nFaces());
    mix(mesh_.nPoints());
    mix(patch.start());
    mix(faces_.size());
    forAll(faces_, f)
    {
        const label faceI = faces_[f];
        mix(faceI);
        mix(cells[f]);
        const face& vertices = meshFaces[faceI];
        mix(vertices.size());
        forAll(vertices, v) mix(vertices[v]);
        for (direction d = 0; d < 3; ++d)
        {
            std::uint64_t bits = 0;
            const scalar value = areas[faceI][d];
            static_assert(sizeof(value) <= sizeof(bits), "face area precision");
            std::memcpy(&bits, &value, sizeof(value));
            mix(bits);
        }
    }

    bool same = fluxValid_ && geometry == fluxGeometry_
        && dt == fluxDt_ && weight == fluxWeight_
        && translationalTemperature_ == fluxTemperature_
        && velocity_.x() == fluxVelocity_.x()
        && velocity_.y() == fluxVelocity_.y()
        && velocity_.z() == fluxVelocity_.z()
        && typeIds_.size() == fluxTypes_.size();
    forAll(typeIds_, i)
    {
        same = same && typeIds_[i] == fluxTypes_[i]
            && cloud_.constProps(typeIds_[i]).mass() == fluxMass_[i]
            && numberDensities_[i] == fluxDensities_[i]
            && stepFlux_[i].size() == accumulatedParcelsToInsert_[i].size();
    }
    if (same)
    {
        ++stats.n2Hit;
        return true;
    }

    ++stats.n2Miss;
    fluxDt_ = dt;
    fluxWeight_ = weight;
    fluxTemperature_ = translationalTemperature_;
    fluxVelocity_ = velocity_;
    fluxGeometry_ = geometry;
    fluxTypes_ = typeIds_;
    fluxDensities_ = numberDensities_;
    fluxMass_.setSize(typeIds_.size());
    stepFlux_.setSize(typeIds_.size());
    forAll(typeIds_, i)
    {
        fluxMass_[i] = cloud_.constProps(typeIds_[i]).mass();
        stepFlux_[i].setSize(accumulatedParcelsToInsert_[i].size());
    }
    fluxValid_ = true;
    return false;
}


void dsmcFreeStreamInflowPatch::controlParcelsBeforeMove()
{
    using Clock = std::chrono::steady_clock;
    const bool profile = profileParallelPhases_;
    const auto start = profile ? Clock::now() : Clock::time_point();
    const label initialSize = profile ? cloud_.size() : 0;
    Random& rndGen = cloud_.rndGen();
    bool parallel = false;
    #ifdef _OPENMP
    parallel =
        parallelInflow_ && cloud_.replicatedMeshActive()
     && cloud_.openmpEnabled() && cloud_.ompNumThreads() > 1
     && !omp_in_parallel() && !omp_get_dynamic() && omp_get_thread_limit() > 1
     && typeid(*this) == typeid(dsmcFreeStreamInflowPatch)
     && typeid(cloud_.porousMeas()) == typeid(dsmcNoPorousMediumMeasurements)
     && typeid(cloud_.coordSystem().dtModel()) == typeid(dsmcConstantTimeStepModel)
     && !mesh_.changing();

    // Construct each re-entrant Random on the serial thread. Keep advancing
    // its stream across chunks and steps; never copy the generator's buffer.
    if (parallel && workerRandom_.size() != cloud_.ompNumThreads())
    {
        workerRandom_.setSize(cloud_.ompNumThreads());
        std::uint32_t base = rndGen.seed();
        base ^= std::uint32_t(cloud_.replicatedMesh().myRank())*0x9e3779b9u;
        base ^= std::uint32_t(patchId_)*0x85ebca6bu;
        base ^= std::uint32_t(mesh_.time().timeIndex())*0xc2b2ae35u;
        forAll(workerRandom_, i)
        {
            std::uint32_t seed = base + (std::uint32_t(i)+1)*0x27d4eb2du;
            seed = (seed ^ (seed >> 16))*0x7feb352du;
            seed = (seed ^ (seed >> 15))*0x846ca68bu;
            seed ^= seed >> 16;
            workerRandom_.set(i, new Random(label(seed & 0x7fffffffu)));
        }
    }
    #endif

    const scalar sqrtPi = sqrt(pi);

    const bool cached = cloud_.phase4Next().fluxCache && prepareFluxCache();
    // compute parcels to insert
    forAll(accumulatedParcelsToInsert_, i)
    {
        const label typeId = typeIds_[i];
        if (cached)
        {
            forAll(accumulatedParcelsToInsert_[i], f)
            {
                accumulatedParcelsToInsert_[i][f] += stepFlux_[i][f];
            }
            continue;
        }
        scalar mass = cloud_.constProps(typeId).mass();

        forAll(accumulatedParcelsToInsert_[i], f)
        {
            const label faceI = faces_[f];
            const vector sF = mesh_.faceAreas()[faceI];
            const scalar fA = mag(sF);

            const scalar deltaT =
                cloud_.deltaTValue
                (
                    mesh_.boundaryMesh()[patchId_].faceCells()[f]
                );

            scalar mostProbableSpeed
            (
                cloud_.maxwellianMostProbableSpeed
                (
                    translationalTemperature_,
                    mass
                )
            );

            // Dotting boundary velocity with the face unit normal
            // (which points out of the domain, so it must be
            // negated), dividing by the most probable speed to form
            // molecularSpeedRatio * cosTheta

            scalar sCosTheta = (velocity_ & -sF/fA )/mostProbableSpeed;

            // From Bird eqn 4.22
            const scalar increment =
                (
                    fA*numberDensities_[i]*deltaT*mostProbableSpeed
                    *
                    (
                        exp(-sqr(sCosTheta)) + sqrtPi*sCosTheta*(1 + erf(sCosTheta))
                    )
                )
                /(2.0*sqrtPi*cloud_.nParticles(patchId_, f));
            if (fluxValid_) stepFlux_[i][f] = increment;
            accumulatedParcelsToInsert_[i][f] += increment;
        }
    }

    const vector faceVelocity = velocity_;
    const scalar faceTranslationalTemperature = translationalTemperature_;
    const scalar faceRotationalTemperature = rotationalTemperature_;
    const scalar faceVibrationalTemperature = vibrationalTemperature_;
    const scalar faceElectronicTemperature = electronicTemperature_;
    const bool ownerGatedInflow = cloud_.controlDict().lookupOrDefault<bool>
    (
        "replicatedMeshOwnerGatedInflow",
        false
    );

    struct InflowFace
    {
        label cell, face;
        vector n, t1, t2;
        List<tetIndices> tets;
        scalarList fractions;
    };
    struct InflowParcel
    {
        const InflowFace* face;
        label typeId, tetPt, ELevel;
        point p;
        vector U;
        scalar ERot;
        labelList vibLevel;
    };

    // Mesh geometry and the tet decomposition are prepared serially below.
    // The workers only read them and the species properties.
    const auto generate = [&](InflowParcel& parcel, Random& random)
    {
        const auto& faceTets = parcel.face->tets;
        const auto& cTriAFracs = parcel.face->fractions;
        const vector& n = parcel.face->n;
        const vector& t1 = parcel.face->t1;
        const vector& t2 = parcel.face->t2;
        const label typeId = parcel.typeId;
        const scalar mass = cloud_.constProps(typeId).mass();

        // Choose a triangle to insert on, based on their relative
        // area

        scalar triSelection = random.sample01<scalar>();

        // Selected triangle
        label selectedTriI = -1;

        forAll(cTriAFracs, triI)
        {
            selectedTriI = triI;

            if (cTriAFracs[triI] >= triSelection)
            {
                break;
            }
        }

        // Randomly distribute the points on the triangle.

        const tetIndices& faceTetIs = faceTets[selectedTriI];

        parcel.p = faceTetIs.faceTri(mesh_).randomPoint(random);

        // Velocity generation
        scalar mostProbableSpeed
        (
            cloud_.maxwellianMostProbableSpeed
            (
                faceTranslationalTemperature,
                mass
            )
        );

        scalar sCosTheta = (faceVelocity & n)/mostProbableSpeed;

        // Coefficients required for Bird eqn 12.5
        scalar uNormProbCoeffA = sCosTheta + sqrt(sqr(sCosTheta) + 2.0);

        scalar uNormProbCoeffB =
            0.5*
            (
                1.0
                + sCosTheta*(sCosTheta - sqrt(sqr(sCosTheta) + 2.0))
            );

        // Equivalent to the QA value in Bird's DSMC3.FOR
        scalar randomScaling = 3.0;

        if (sCosTheta < -3)
        {
            randomScaling = mag(sCosTheta) + 1;
        }

        scalar P = -1;

        // Normalised candidates for the normal direction velocity
        // component
        scalar uNormal;
        scalar uNormalThermal;

        if(abs(faceVelocity & n) > VSMALL)
        {
            // Select a velocity using Bird eqn 12.5
            do
            {
                uNormalThermal =
                    randomScaling*(2.0*random.sample01<scalar>() - 1);

                uNormal = uNormalThermal + sCosTheta;

                if (uNormal < 0.0)
                {
                    P = -1;
                }
                else
                {
                    P = 2.0*uNormal/uNormProbCoeffA
                        *exp(uNormProbCoeffB - sqr(uNormalThermal));
                }

            } while (P < random.sample01<scalar>());
        }
        else
        {
            uNormal = sqrt(-log(random.sample01<scalar>()));
        }

        parcel.U =
            sqrt(physicoChemical::k.value()*faceTranslationalTemperature/mass)
            *(
                random.GaussNormal<scalar>()*t1
                + random.GaussNormal<scalar>()*t2
            )
            + (t1 & faceVelocity)*t1
            + (t2 & faceVelocity)*t2
            + mostProbableSpeed*uNormal*n;

        const auto& props = cloud_.constProps(typeId);
        if (parallel)
        {
            parcel.ERot = cloud_.equipartitionRotationalEnergy
            (
                faceRotationalTemperature, props.rotationalDegreesOfFreedom(), random
            );
            parcel.vibLevel = cloud_.equipartitionVibrationalEnergyLevel
            (
                faceVibrationalTemperature, props.nVibrationalModes(), typeId, random
            );
            parcel.ELevel = cloud_.equipartitionElectronicLevel
            (
                faceElectronicTemperature, props.electronicDegeneracyList(),
                props.electronicEnergyList(), random
            );
        }
        else
        {
            parcel.ERot = cloud_.equipartitionRotationalEnergy
            (
                faceRotationalTemperature, props.rotationalDegreesOfFreedom()
            );
            parcel.vibLevel = cloud_.equipartitionVibrationalEnergyLevel
            (
                faceVibrationalTemperature, props.nVibrationalModes(), typeId
            );
            parcel.ELevel = cloud_.equipartitionElectronicLevel
            (
                faceElectronicTemperature, props.electronicDegeneracyList(),
                props.electronicEnergyList()
            );
        }
        parcel.tetPt = faceTetIs.tetPt();
    };

    // Keep all mutation (owner recheck, tracker, porous measurements, arena
    // and list insertion) in the original face/species/parcel order.
    const auto commit = [&](const InflowParcel& parcel)
    {
        const label cell = parcel.face->cell;
        cloud_.addNewParcel
        (
            parcel.p, parcel.U, cloud_.coordSystem().RWF(cell),
            parcel.ERot, parcel.ELevel, cell, parcel.face->face,
            parcel.tetPt, parcel.typeId, patchId(), 0, parcel.vibLevel
        );
    };

    // Bound geometry and parcel storage separately. A single face/species
    // can span several batches without re-rounding its accumulator.
    InflowFace serialPlan;
    List<InflowFace> plans(parallel ? min(label(1024), faces_.size()) : 0);
    List<InflowParcel> batch(parallel ? 8192 : 0);

    // These RWF implementations return 1 or read a cell field that does
    // not change during injection. Keep unknown coordinate models serial.
    const bool ordered = parallel && batchCommit_ &&
    (
        typeid(cloud_.coordSystem()) == typeid(dsmcCartesian)
     || typeid(cloud_.coordSystem()) == typeid(dsmcAxisymmetric)
     || typeid(cloud_.coordSystem()) == typeid(dsmcSpherical)
    );
    const label origProc = ordered ? Pstream::myProcNo() : -1;
    const label minBatch = max(label(64), workerRandom_.size());
    struct Slot
    {
        const InflowParcel* source;
        scalar rwf;
    };
    List<Slot> slots(ordered ? batch.size() : 0);
    List<dsmcParcel*> ptrs(slots.size());
    label nPlans = 0, pending = 0;
    bool parallelHit = false, batchHit = false;

    #ifdef _OPENMP
    // Master only. Recheck ownership even if the earlier face gate was
    // disabled. Unowned draws have advanced their RNG but consume no ID.
    const auto prepare = [&]() -> label
    {
        label count = 0;
        const InflowFace* last = nullptr;
        bool owned = false;
        scalar rwf = 0;
        for (label i = 0; i < pending; ++i)
        {
            if (last != batch[i].face)
            {
                last = batch[i].face;
                owned = cloud_.ownsCellForInjection(last->cell);
                if (owned) rwf = cloud_.coordSystem().RWF(last->cell);
            }
            if (owned)
            {
                // Let the serial setter report invalid levels in the
                // original order, before reserving any IDs or slots.
                const labelList& levels = batch[i].vibLevel;
                forAll(levels, mode)
                {
                    if (levels[mode] < 0) return 0;
                }
                slots[count].source = &batch[i];
                slots[count++].rwf = rwf;
            }
        }
        return count < minBatch ? 0 : count;
    };
    #endif

    const auto flush = [&]()
    {
        if (!pending) return;
        const auto t0 = profile ? Clock::now() : Clock::time_point();
        Clock::time_point generated, prepared, allocating, allocated;
        label refills = 0, indexedRefills = 0;
        bool multi = false;
        label ready = 0;
        // Leave counter rollover and its warning to the original constructor.
        const bool tryBatch =
            ordered && pending >= minBatch
         && particle::particleCount_ >= 0
         && particle::particleCount_ <= labelMax - pending;
        #ifdef _OPENMP
        const label firstId = tryBatch ? particle::particleCount_ : 0;
        #pragma omp parallel num_threads(workerRandom_.size()) if(pending > 1)
        {
            const int tid = omp_get_thread_num();
            if (!tid) multi = omp_get_num_threads() > 1;
            Random& rng = workerRandom_[tid];
            #pragma omp for schedule(static)
            for (label i = 0; i < pending; ++i) generate(batch[i], rng);

            if (tryBatch && omp_get_num_threads() > 1)
            {
                // The generate barrier precedes the only writer of the ID
                // counter. Workers do not touch it or the arena magazines.
                #pragma omp master
                {
                    if (profile) generated = Clock::now();
                    ready = prepare();
                    if (ready)
                    {
                        if (profile) allocating = Clock::now();
                        if (bulkAllocate_)
                        {
                            dsmcParcel::allocateInflowSlots
                            (
                                ptrs.begin(), ready, refills, indexedRefills
                            );
                        }
                        else
                        {
                            for (label i = 0; i < ready; ++i)
                            {
                                ptrs[i] = static_cast<dsmcParcel*>
                                (
                                    dsmcParcel::operator new(sizeof(dsmcParcel))
                                );
                            }
                        }
                        if (profile) allocated = Clock::now();
                    }
                    particle::particleCount_ += ready;
                    if (profile) prepared = Clock::now();
                }
                #pragma omp barrier
                #pragma omp for schedule(static) nowait
                for (label i = 0; i < ready; ++i)
                {
                    const Slot& slot = slots[i];
                    const InflowParcel& p = *slot.source;
                    ptrs[i] = ::new (ptrs[i]) dsmcParcel
                    (
                        cloud_.mesh(), p.p, p.U, slot.rwf, p.ERot, p.ELevel,
                        p.face->cell, p.face->face, p.tetPt, p.typeId,
                        patchId_, p.vibLevel,
                        dsmcParcel::InflowOrigin{origProc, firstId + i}
                    );
                }
            }
        }
        #endif
        const auto constructed = profile ? Clock::now() : Clock::time_point();
        if (!(tryBatch && multi)) generated = constructed;
        const label oldSize = profile ? cloud_.size() : 0;
        if (ready)
        {
            // The team has joined. Preserve addNewParcel's serial side
            // effects, including addParticle's ordered views and caches.
            const bool track = patchId_ != -1 && cloud_.trackerActive();
            for (label i = 0; i < ready; ++i)
            {
                const Slot& slot = slots[i];
                if (track)
                {
                    const InflowParcel& p = *slot.source;
                    cloud_.tracker().trackFaceTransition
                    (
                        p.typeId, p.U, slot.rwf, p.face->face
                    );
                }
                cloud_.porousMeas().additionInteraction(*ptrs[i], patchId_);
                cloud_.addParticle(ptrs[i]);
            }
        }
        else
        {
            for (label i = 0; i < pending; ++i) commit(batch[i]);
        }
        if (profile)
        {
            const auto published = Clock::now();
            const double elapsed = std::chrono::duration<double>(published-generated).count();
            generateSeconds_ += std::chrono::duration<double>(generated-t0).count();
            commitSeconds_ += elapsed;
            if (ready)
            {
                batchHit = true;
                ++batches_;
                batchParcels_ += ready;
                maxBatch_ = max(maxBatch_, ready);
                fullBatches_ += ready == batch.size();
                prepareSeconds_ += std::chrono::duration<double>(prepared-generated).count();
                allocateSeconds_ += std::chrono::duration<double>(allocated-allocating).count();
                if (bulkAllocate_)
                {
                    ++bulkBatches_;
                    bulkParcels_ += ready;
                    bulkRefills_ += refills;
                    indexedRefills_ += indexedRefills;
                }
                constructSeconds_ += std::chrono::duration<double>(constructed-prepared).count();
                publishSeconds_ += std::chrono::duration<double>(published-constructed).count();
            }
            else if (batchCommit_)
            {
                ++fallbackBatches_;
                fallbackSeconds_ += elapsed;
            }
            if (multi && cloud_.size() > oldSize)
            {
                parallelHit = true;
                parallelParcels_ += cloud_.size() - oldSize;
            }
        }
        pending = 0;
    };

    // insert parcels
    forAll(faces_, f)
    {
        const label faceI = faces_[f];
        const label cellI = cells_[f];
        const bool ownerFace =
            !ownerGatedInflow || cloud_.ownsCellForInjection(cellI);

        if (!ownerFace)
        {
            forAll(typeIds_, m)
            {
                scalar& faceAccumulator = accumulatedParcelsToInsert_[m][f];
                label nI = max(label(faceAccumulator), 0);

                if ((faceAccumulator - nI) > rndGen.sample01<scalar>())
                {
                    ++nI;
                }

                faceAccumulator -= nI;
            }

            continue;
        }

        if (parallel && nPlans == plans.size())
        {
            flush();
            nPlans = 0;
        }
        InflowFace& plan = parallel ? plans[nPlans++] : serialPlan;
        plan.face = faceI;
        plan.cell = cellI;
        const vector fC = mesh_.faceCentres()[faceI];
        const vector sF = mesh_.faceAreas()[faces_[f]];

        scalar fA = mag(sF);

        List<tetIndices>& faceTets = plan.tets;
        faceTets = polyMeshTetDecomposition::faceTetIndices
        (
            mesh_,
            faceI,
            cellI
        );

        // Cumulative triangle area fractions
        scalarList& cTriAFracs = plan.fractions;
        cTriAFracs.setSize(faceTets.size());

        scalar previousCumulativeSum = 0.0;

        forAll(faceTets, triI)
        {
            const tetIndices faceTetIs = faceTets[triI];

            cTriAFracs[triI] =
                faceTetIs.faceTri(mesh_).mag()/fA
                + previousCumulativeSum;

            previousCumulativeSum = cTriAFracs[triI];
        }

        // Force the last area fraction value to 1.0 to avoid any
        // rounding/non-flat face errors giving a value < 1.0
        cTriAFracs.last() = 1.0;

        // Normal unit vector *negative* so normal is pointing into the
        // domain
        vector n = sF;
        n /= -mag(n);

        //- Wall tangential unit vector. Use the direction between the
        //  face centre and the first vertex in the list
        vector t1 = fC - mesh_.points()[mesh_.faces()[faceI][0]];
        t1 /= mag(t1);

        //- Other tangential unit vector.  Rescaling in case face is not
        //  flat and n and t1 aren't perfectly orthogonal
        vector t2 = n^t1;
        t2 /= mag(t2);
        plan.n = n;
        plan.t1 = t1;
        plan.t2 = t2;

        forAll(typeIds_, m)
        {
            const label typeId = typeIds_[m];

            scalar& faceAccumulator = accumulatedParcelsToInsert_[m][f];

            // Number of whole particles to insert
            label nI = max(label(faceAccumulator), 0);

            // Add another particle with a probability proportional to the
            // remainder of taking the integer part of faceAccumulator
            if ((faceAccumulator - nI) > rndGen.sample01<scalar>())
            {
                nI++;
            }

            faceAccumulator -= nI;

            for (label i = 0; i < nI; ++i)
            {
                if (parallel)
                {
                    if (pending == batch.size()) flush();
                    InflowParcel& parcel = batch[pending++];
                    parcel.face = &plan;
                    parcel.typeId = typeId;
                }
                else
                {
                    // Keep the original count, generate, add RNG ordering.
                    InflowParcel parcel;
                    parcel.face = &plan;
                    parcel.typeId = typeId;
                    const auto t0 = profile ? Clock::now() : Clock::time_point();
                    generate(parcel, rndGen);
                    const auto t1 = profile ? Clock::now() : Clock::time_point();
                    commit(parcel);
                    if (profile)
                    {
                        generateSeconds_ += std::chrono::duration<double>(t1-t0).count();
                        const double dt = std::chrono::duration<double>(Clock::now()-t1).count();
                        commitSeconds_ += dt;
                        if (batchCommit_) fallbackSeconds_ += dt;
                    }
                }
            }
        }
    }
    if (pending) flush();

    if (profile)
    {
        ++calls_;
        hits_ += parallelHit;
        batchHits_ += batchHit;
        parcels_ += cloud_.size() - initialSize;
        totalSeconds_ += std::chrono::duration<double>(Clock::now()-start).count();
        if (calls_ == 1 || mesh_.time().value() >= mesh_.time().endTime().value() - SMALL)
        {
            std::fprintf
            (
                stdout,
                "Phase4 inflow rank=%d patch=%s calls=%llu hits=%llu parcels=%llu"
                " parallelParcels=%llu plan_s=%.17g generate_s=%.17g commit_s=%.17g total_s=%.17g\n",
                int(cloud_.replicatedMeshActive() ? cloud_.replicatedMesh().myRank() : Pstream::myProcNo()),
                patchName_.c_str(), calls_, hits_, parcels_, parallelParcels_,
                totalSeconds_ - generateSeconds_ - commitSeconds_,
                generateSeconds_, commitSeconds_, totalSeconds_
            );
            if (batchCommit_)
            {
                std::fprintf
                (
                    stdout,
                    "Phase4 inflowBatch rank=%d patch=%s calls=%llu hits=%llu"
                    " batches=%llu parcels=%llu maxBatch=%d fullBatches=%llu"
                    " fallbackBatches=%llu prepare_s=%.17g construct_s=%.17g"
                    " publish_s=%.17g fallback_s=%.17g\n",
                    int(cloud_.replicatedMeshActive() ? cloud_.replicatedMesh().myRank() : Pstream::myProcNo()),
                    patchName_.c_str(), calls_, batchHits_, batches_, batchParcels_,
                    int(maxBatch_), fullBatches_, fallbackBatches_,
                    prepareSeconds_, constructSeconds_, publishSeconds_, fallbackSeconds_
                );
                std::fprintf
                (
                    stdout,
                    "Phase4 inflowBulk rank=%d patch=%s calls=%llu enabled=%d"
                    " batches=%llu parcels=%llu bulkBatches=%llu bulkParcels=%llu"
                    " bulkRefills=%llu indexedRefills=%llu"
                    " allocate_s=%.17g otherPrepare_s=%.17g\n",
                    int(cloud_.replicatedMeshActive() ? cloud_.replicatedMesh().myRank() : Pstream::myProcNo()),
                    patchName_.c_str(), calls_, int(bulkAllocate_), batches_, batchParcels_,
                    bulkBatches_, bulkParcels_, bulkRefills_, indexedRefills_,
                    allocateSeconds_, prepareSeconds_ - allocateSeconds_
                );
            }
            std::fflush(stdout);
        }
    }
}

void dsmcFreeStreamInflowPatch::controlParcelsBeforeCollisions()
{

}

void dsmcFreeStreamInflowPatch::controlParcelsAfterCollisions()
{
}

void dsmcFreeStreamInflowPatch::output
(
    const fileName& fixedPathName,
    const fileName& timePath
)
{
}

void dsmcFreeStreamInflowPatch::updateProperties(const dictionary& newDict)
{
    //- the main properties should be updated first
    updateBoundaryProperties(newDict);

//     setProperties();
}



void dsmcFreeStreamInflowPatch::setProperties()
{
    velocity_ = propsDict_.lookup("velocity");
    translationalTemperature_ = readScalar(propsDict_.lookup("translationalTemperature"));
    rotationalTemperature_ = propsDict_.lookupOrDefault<scalar>("rotationalTemperature", 0.0);
    vibrationalTemperature_ = propsDict_.lookupOrDefault<scalar>("vibrationalTemperature", 0.0);
    electronicTemperature_ = propsDict_.lookupOrDefault<scalar>("electronicTemperature", 0.0);

    //  read in the type ids

    const List<word> molecules (propsDict_.lookup("typeIds"));

    if(molecules.size() == 0)
    {
        FatalErrorIn("dsmcFreeStreamInflowPatch::dsmcFreeStreamInflowPatch()")
            << "Cannot have zero typeIds being inserted." << nl << "in: "
            << mesh_.time().system()/"boundariesDict"
            << exit(FatalError);
    }

    DynamicList<word> moleculesReduced(0);

    forAll(molecules, i)
    {
        const word moleculeName(molecules[i]);

        if(findIndex(moleculesReduced, moleculeName) == -1)
        {
            moleculesReduced.append(moleculeName);
        }
    }

    moleculesReduced.shrink();

    //  set the type ids

    typeIds_.setSize(moleculesReduced.size(), -1);

    forAll(moleculesReduced, i)
    {
        const word moleculeName(moleculesReduced[i]);

        label typeId(findIndex(cloud_.typeIdList(), moleculeName));

        if(typeId == -1)
        {
            FatalErrorIn("dsmcFreeStreamInflowPatch::dsmcFreeStreamInflowPatch()")
                << "Cannot find typeId: " << moleculeName << nl << "in: "
                << mesh_.time().system()/"boundariesDict"
                << exit(FatalError);
        }

        typeIds_[i] = typeId;
    }

    // read in the mass density per specie

    const dictionary& numberDensitiesDict
    (
        propsDict_.subDict("numberDensities")
    );

    numberDensities_.clear();

    numberDensities_.setSize(typeIds_.size(), 0.0);

    forAll(numberDensities_, i)
    {
        numberDensities_[i] = readScalar
        (
            numberDensitiesDict.lookup(moleculesReduced[i])
        );
    }

    // set the accumulator

    accumulatedParcelsToInsert_.setSize(typeIds_.size());

    forAll(accumulatedParcelsToInsert_, m)
    {
        accumulatedParcelsToInsert_[m].setSize(nFaces_, 0.0);
    }
}


void dsmcFreeStreamInflowPatch::setNewBoundaryFields()
{
    patchId_ = mesh_.boundaryMesh().findPatchID(patchName_);

    const polyPatch& patch = mesh_.boundaryMesh()[patchId_];

    //- initialise data members
    faces_.setSize(patch.size());
    cells_.setSize(patch.size());

    //- loop through all faces and set the boundary cells
    //- no conflict with parallelisation because the faces are unique

    nFaces_ = 0;
    patchSurfaceArea_ = 0.0;

    for(label i = 0; i < patch.size(); i++)
    {
        label globalFaceI = patch.start() + i;

        faces_[i] = globalFaceI;
        cells_[i] = patch.faceCells()[i];
        nFaces_++;
        patchSurfaceArea_ += mag(mesh_.faceAreas()[globalFaceI]);
    }

    if(Pstream::parRun())
    {
        reduce(patchSurfaceArea_, sumOp<scalar>());
    }

   forAll(accumulatedParcelsToInsert_, m)
    {
        accumulatedParcelsToInsert_[m].setSize(nFaces_, 0.0);
    }
}


} // End namespace Foam

// ************************************************************************* //
