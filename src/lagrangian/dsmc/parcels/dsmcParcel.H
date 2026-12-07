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

Class
    Foam::dsmcParcel

Description
    DSMC parcel class

SourceFiles
    dsmcParcelI.H
    dsmcParcel.C
    dsmcParcelIO.C

\*---------------------------------------------------------------------------*/

#ifndef dsmcParcel_H
#define dsmcParcel_H

#include "particle.H"
#include "IOstream.H"
#include "autoPtr.H"
#include "contiguous.H"
#include "../dsmcFastRng.H"
#include <vector>
#include <algorithm>
#include <cstdint>
#include <utility>
#include <memory>
#include <atomic>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward declaration of classes
class dsmcCloud;

class dsmcParcel;

//- batchcompact 27.7: one contiguous array of parcel pointers that is live
//  while the compaction runs (the staging lists of the batched DLB
//  migration).  The union of all spans must be exactly the set of parcels
//  in the cloud.
struct dsmcParcelSpan
{
    void* const* data;
    long long n;
};

//- memory_opt.md 22.3 F: plan of a post-DLB arena compaction.  evacBase is
//  the ascending list of the base addresses of the blocks to be emptied
//  (their parcels are copied to free slots of the other blocks, after which
//  the ordinary trim returns the then completely free blocks).
struct dsmcArenaCompactPlan
{
    long long blocksBefore;
    long long mmapBlocks;
    long long freeSlotsBefore;
    long long inUse;            //- slots in use after the magazine flush
    long long retainSlots;      //- free slots that must remain
    long long canRemove;        //- floor((free - retain)/slotsPerBlock)
    long long evacBlocks;       //- blocks selected for emptying
    long long evacFullyFree;    //- of which already completely free
    long long expectedParcels;  //- in-use slots inside the selected blocks
    double wallPlan;
    // mem22o: VMA protection and fast-path bookkeeping
    long long vmaNow;           //- mappings of the process before the return
    long long vmaLimit;         //- allowed mappings after the return
    long long vmaEstDelta;      //- estimated change of the mapping count
    long long vmaDroppedBlocks; //- selected blocks given up to stay below it
    long long vmaDroppedSegments;
    std::vector<std::uintptr_t> evacBase;
    std::uintptr_t blockBytes;
    std::size_t slotSize;
    long long blockParcels;

    dsmcArenaCompactPlan()
    :
        blocksBefore(0), mmapBlocks(0), freeSlotsBefore(0), inUse(0),
        retainSlots(0), canRemove(0), evacBlocks(0), evacFullyFree(0),
        expectedParcels(0), wallPlan(0.0),
        vmaNow(0), vmaLimit(0), vmaEstDelta(0), vmaDroppedBlocks(0),
        vmaDroppedSegments(0), evacBase(), blockBytes(0),
        slotSize(0), blockParcels(0)
    {}

    //- Index (evacuated block position * slots per block + slot) of the
    //  slot containing p, or -1 if p is not inside a selected block
    inline long long find(const void* p) const
    {
        const std::uintptr_t a = reinterpret_cast<std::uintptr_t>(p);
        auto it = std::upper_bound(evacBase.begin(), evacBase.end(), a);
        if (it == evacBase.begin())
        {
            return -1;
        }
        --it;
        const std::uintptr_t off = a - *it;
        if (off >= blockBytes)
        {
            return -1;
        }
        return
            static_cast<long long>(it - evacBase.begin())*blockParcels
          + static_cast<long long>(off/slotSize);
    }
};

//- memory_opt.md 22b.C: dsmcParcel slot-arena block statistics.  The
//  magazine slots cached by the OpenMP threads are not on the free list, so
//  they count as in use.
struct dsmcArenaStats
{
    long long blocks;           //- blocks currently owned by the arena
    long long mmapBlocks;       //- of which mmap'd (the only ones that can be returned)
    long long fullyFreeBlocks;  //- blocks with every slot on the free list
    long long freeSlots;        //- length of the free list
    long long inUse;            //- slots handed out (parcels + magazine slots)
    long long blockAllocs;      //- cumulative block allocations (counter)
    long long hist[6];          //- in-use fraction: 0, (0,25], (25,50], (50,75], (75,100), 100 %
    long long trimmedBlocks;    //- blocks returned by the trim that produced these stats
    long long freeSlotsAfter;   //- free slots after the trim
    double wall;                //- wall seconds of the measuring/trimming call

    dsmcArenaStats()
    :
        blocks(0), mmapBlocks(0), fullyFreeBlocks(0), freeSlots(0), inUse(0),
        blockAllocs(0), trimmedBlocks(0), freeSlotsAfter(0), wall(0.0)
    {
        for (int i = 0; i < 6; ++i)
        {
            hist[i] = 0;
        }
    }
};

// Forward declaration of friend functions
/*Ostream& operator<<
(
    Ostream&,
    const dsmcParcel&
)*/


/*---------------------------------------------------------------------------*\
                         Class dsmcParcel Declaration
\*---------------------------------------------------------------------------*/

class dsmcParcel
:
      public particle
{
public:

    //- Largest number of vibrational modes a parcel can carry (A2: the
    //  levels are stored inside the parcel).  Equal to the capacity of the
    //  flat migration record (TransferData); exceeding it is a FatalError
    //  (constantProperties constructor at start-up, setters at run time).
    enum { maxVibModes = 4 };

    class VibView
    {
        const uint16_t* narrow_;
        const label* wide_;
        label size_;
    public:
        VibView(const uint16_t* narrow, const label* wide, label n)
        : narrow_(narrow), wide_(wide), size_(n) {}
        label size() const { return size_; }
        label operator[](label i) const { return wide_ ? wide_[i] : narrow_[i]; }
    };

    //- Class to hold DSMC particle constant properties
    class constantProperties
    {
        // Private data

            //- Particle type deduced from its other properties
            //  0: electron, 10: atom, 11: ionised atom,
            //  20: neutral diatomic molecule, 21: ionised diatomic molecule
            //  30: neutral polyatomic molecule, 31: ionised polyatomic molecule
            label type_;

            //- Particle mass [kg] (constant)
            scalar mass_;

            //- Particle hard sphere diameter [m] (constant)
            scalar d_;

            //- Rotational degrees of freedom
            scalar rotationalDegreesOfFreedom_;

            //- Number of vibrational modes
            label nVibrationalModes_;

            //- Degeneracy of each vibrational mode
            labelList vibrationalDegeneracyList_;

            //- Viscosity index
            scalar omega_;

            //- VSS scattering parameter
            scalar alpha_;

            //- Characteristic vibrational temperature
            scalarList thetaV_;

            //- Characteristic dissociation temperature
            scalar thetaD_;

            //- Reference vibrational relaxation number
            scalarList Zref_;

            //- Reference temperature for reference vibrational relaxation
            //  number
            scalarList TrefZv_;

            //- Characteristic dissociation quantum level
            labelList charDissQuantumLevel_;

            //- Ionisation temperature
            scalar ionisationTemperature_;

            //- Charge state (0 for neutrals, 1 for ions, -1 for electrons)
            label charge_;

            //- Number of electronic energy/degeneracy levels
            label nElectronicLevels_;

            //- Scalar list of electronic energy levels [J]
            scalarList electronicEnergyList_;

            //- Degeneracy of each electronic level
            labelList electronicDegeneracyList_;

    public:

        // Constructors

            //- Null constructor, allows List of constantProperties to be
            //  created before the contents is initialised
            inline constantProperties();

            //- Constructor from dictionary
            inline constantProperties(const dictionary& dict);


        // Member functions

            //- Return const access to the type of particle
            inline label type() const;

            //- Return const access to the particle mass
            inline scalar mass() const;

            //- Return const access to the particle diameter
            inline scalar d() const;

            //- Return the reference total collision cross section
            inline scalar sigmaT() const;

            //- Return the rotational degrees of freedom
            inline scalar rotationalDegreesOfFreedom() const;

            //- Return the number of vibrational modes
            inline label nVibrationalModes() const;

            //- Return the degeneracy for the vibrational mode m
            inline label vibrationalDegeneracy_m(const label mode) const;

            //- Return the degeneracy of each vibrational mode
            inline const labelList& vibrationalDegeneracyList() const;

            //- Return the viscosity index
            inline scalar omega() const;

            //- Return the VSS scattering parameter
            inline scalar alpha() const;

            //- Return the characteristic vibrational temperature for a given
            //  vibrational energy mode
            inline scalar thetaV_m(const label mode) const;

            //- Return the characteristic vibrational temperature
            inline const scalarList& thetaV() const;

            //- Return the characteristic dissociation temperature
            inline scalar thetaD() const;

            //- Return the characteristic vibrational relaxation number for a
            //  given vibrational energy mode
            inline scalar Zref_m(const label mode) const;

            //- Return the characteristic vibrational relaxation number
            inline const scalarList& Zref() const;

            //- Return the reference temperature for the characteristic
            //  vibrational relaxation number for a given vibrational energy
            //  mode
            inline scalar TrefZv_m(const label mode) const;

            //- Return the reference temperature for the characteristic
            //  vibrational relaxation number
            inline const scalarList& TrefZv() const;

            //- Return the characteristic dissociation level for a given
            //  vibrational energy mode
            inline label charDissQuantumLevel_m(const label mode) const;

            //- Return the characteristic dissociation level
            inline const labelList& charDissQuantumLevel() const;

            //- Return the vibrational energy of a given vibrational energy mode
            inline scalar eVib_m(const label mode, const label vibLevel) const;

            //- Return the total vibrational energy given the vibrational level
            //  for each mode
            inline scalar eVib_tot(const UList<label>& vibLevel) const;
            inline scalar eVib_tot(const VibView& vibLevel) const;

            //- Return the vibrational energy for each vibrational energy mode
            //  given the vibrational level for each mode
            inline scalarList eVib(const UList<label>& vibLevel) const;
            inline scalarList eVib(const VibView& vibLevel) const;

            //- Return the ionisation temperature
            inline scalar ionisationTemperature() const;

            //- Return the particle's charge state
            inline label charge() const;

            //- Return the number of electronic energy levels
            inline label nElectronicLevels() const;

            //- Return the energy (J) associated to each electronic level
            inline const scalarList& electronicEnergyList() const;

            //- Return the degeneracy of each electronic level
            inline const labelList& electronicDegeneracyList() const;
    };


    //- Class used to store info about parcels stuck on a sticking wall
    class StuckParcel
    {
        protected:

            // Protected data

              //- Store temperature of wall particle is stuck to
              //  [0]: local temperature, [1]: patch id, [2]: local face,
              //  [3]: pre-interaction energy
              scalarField wallTemperature_;

              //- Store vectors of wall particle is stuck to
              //  [0 and 1]: first and second wall unit tangential vectors,
              //  [2]: wall unit normal vector, [3]: pre-interaction momentum
              vectorField wallVectors_;


            // Protected member functions

              //- Construct and return a clone
              StuckParcel* clone() const
              {
                  return new StuckParcel(*this);
              }


        public:

            // Constructors

                //- Construct from components
                StuckParcel()
                :
                    wallTemperature_(scalarField(4, 0.0)),
                    wallVectors_(vectorField(4, vector::zero))
                {}

                //- M7 phase 1: stuck parcels are rare; route their
                //  allocation through a small dedicated arena so the
                //  general heap is not fragmented by desorption cycles.
                static void* operator new(size_t sz);
                static void operator delete(void* ptr) noexcept;

                StuckParcel
                (
                    const scalarField& wallTemperature,
                    const vectorField& wallVector
                )
                :
                    wallTemperature_(wallTemperature),
                    wallVectors_(wallVector)
                {}

                //- Copy constructor
                StuckParcel
                (
                    const StuckParcel& sP
                )
                :
                    wallTemperature_(sP.wallTemperature_),
                    wallVectors_(sP.wallVectors_)
                {}


            // Destructor

                ~StuckParcel(){}


            // Member functions



            // Access

                //- Return const access to wallTemperature
                inline const scalarField& wallTemperature() const
                {
                    return wallTemperature_;
                }

                //- Return const access to wallVectors
                inline const vectorField& wallVectors() const
                {
                    return wallVectors_;
                }


            // Edit

                //- Return access to wallTemperature
                inline scalarField& wallTemperature()
                {
                    return wallTemperature_;
                }

                //- Return access to wallVectors
                inline vectorField& wallVectors()
                {
                    return wallVectors_;
                }


            // Operators

                //- Assignment operator
                StuckParcel& operator=(const StuckParcel& sP)
                {
                     wallTemperature_ = sP.wallTemperature_;
                     wallVectors_ = sP.wallVectors_;

                     return *this;
                }

                //- Istream operator
                friend Istream& operator>>
                (
                    Istream& is,
                    StuckParcel& sP
                )
                {
                    if (is.format() == IOstream::ASCII)
                    {
                        is >> sP.wallTemperature_;
                        is >> sP.wallVectors_;
                    }
                    else
                    {
                        is >> sP.wallTemperature_;
                        is >> sP.wallVectors_;
                    }

                    // Check state of Istream
                    is.check
                    (
                        "Foam::Istream& Foam::operator>>"
                        "(Foam::Istream&, Foam::dsmcParcel::TrackedParcel&)"
                    );

                    return is;
                }

                //- Ostream operator
                friend Ostream& operator<<
                (
                    Ostream& os,
                    const StuckParcel& sP
                )
                {
                    if (os.format() == IOstream::ASCII)
                    {
                        os << sP.wallTemperature_ << token::SPACE
                           << sP.wallVectors_;
                    }
                    else
                    {
                        os << sP.wallTemperature_
                           << sP.wallVectors_;
                    }

                    // Check state of Ostream
                    os.check
                    (
                        "Foam::Ostream& Foam::operator<<"
                        "(Foam::Ostream&, const Foam::dsmcParcel::StuckParcel&)"
                    );

                    return os;
                }

    };

    //- Class used to track randomly-selected parcels
    class TrackedParcel
    {
        public:

            // Static data

              //- Number of tracked parcels having exited the domain
              static label nDELETED;


        protected:

            // Protected data

              //- Is the parcel being tracked
              bool tracked_;

              //- Patch iD of the boundary where the parcel is being added
              label inPatchId_;

              //- Record the parcel's trajectory
              bool storePositions_;

              //- Time at which the parcel was selected as a tracer
              scalar t0_;

              //- Parcel's initial position
              vector initialPosition_;

              //- Parcel's current position
              vector currentPosition_;

              //- Distance travelled
              vector distanceTravelled_;

              //- Mean squared displacement
              vector msd_;

              //- A data structure holding the position of the tracked parcel
              //  versus time
              //DynamicList<FixedList<scalar, 4>> parcelTrajectory_;


            // Protected member functions

              //- Construct and return a clone
              TrackedParcel* clone() const
              {
                  return new TrackedParcel(*this);
              }



        public:

            // Constructors

                //- Construct from components
                TrackedParcel()
                :
                    tracked_(false),
                    inPatchId_(-1),
                    storePositions_(false),
                    t0_(0.0),
                    initialPosition_(vector::zero),
                    currentPosition_(vector::zero),
                    distanceTravelled_(vector::zero),
                    msd_(vector::zero)//,
                    //parcelTrajectory_()
                {
                    //Info << "Construct from components" << endl;
                }

                TrackedParcel
                (
                    const label& inPatchId,
                    const scalar& initialTime,
                    const vector& initialPosition
                )
                :
                    tracked_(true),
                    inPatchId_(inPatchId),
                    storePositions_(false),
                    t0_(initialTime),
                    initialPosition_(initialPosition),
                    currentPosition_(initialPosition),
                    distanceTravelled_(vector::zero),
                    msd_(vector::zero)//,
                    //parcelTrajectory_()
                {}

                TrackedParcel
                (
                    const bool& tracked,
                    const label& inPatchId,
                    const scalar& initialTime,
                    const vector& initialPosition
                )
                :
                    tracked_(tracked),
                    inPatchId_(inPatchId),
                    storePositions_(false),
                    t0_(initialTime),
                    initialPosition_(initialPosition),
                    currentPosition_(initialPosition),
                    distanceTravelled_(vector::zero),
                    msd_(vector::zero)//,
                    //parcelTrajectory_()
                {}

                TrackedParcel
                (
                    const bool& tracked,
                    const label& inPatchId,
                    const bool& storePositions,
                    const scalar& initialTime,
                    const vector& initialPosition
                )
                :
                    tracked_(tracked),
                    inPatchId_(inPatchId),
                    storePositions_(storePositions),
                    t0_(initialTime),
                    initialPosition_(initialPosition),
                    currentPosition_(initialPosition),
                    distanceTravelled_(vector::zero),
                    msd_(vector::zero)//,
                    //parcelTrajectory_()
                {}

                TrackedParcel
                (
                    const bool& tracked,
                    const label& inPatchId,
                    const scalar& initialTime,
                    const vector& initialPosition,
                    const vector& distanceTravelled
                )
                :
                    tracked_(tracked),
                    inPatchId_(inPatchId),
                    storePositions_(false),
                    t0_(initialTime),
                    initialPosition_(initialPosition),
                    currentPosition_(initialPosition),
                    distanceTravelled_(distanceTravelled),
                    msd_(vector::zero)//,
                    //parcelTrajectory_()
                {}

                TrackedParcel
                (
                    const bool& tracked,
                    const label& inPatchId,
                    const bool& storePositions,
                    const scalar& initialTime,
                    const vector& initialPosition,
                    const vector& distanceTravelled//,
                    //const DynamicList<FixedList<scalar, 4>>& parcelTrajectory
                )
                :
                    tracked_(tracked),
                    inPatchId_(inPatchId),
                    storePositions_(storePositions),
                    t0_(initialTime),
                    initialPosition_(initialPosition),
                    currentPosition_(initialPosition),
                    distanceTravelled_(distanceTravelled),
                    msd_(vector::zero)//,
                    //parcelTrajectory_(parcelTrajectory)
                {}

                //- Copy constructor
                TrackedParcel
                (
                    const TrackedParcel& tP
                )
                :
                    tracked_(tP.tracked_),
                    inPatchId_(tP.inPatchId_),
                    storePositions_(tP.storePositions_),
                    t0_(tP.t0_),
                    initialPosition_(tP.initialPosition_),
                    currentPosition_(tP.currentPosition_),
                    distanceTravelled_(tP.distanceTravelled_),
                    msd_(tP.msd_)//,
                    //parcelTrajectory_(tP.parcelTrajectory_)
                {}

                //- Construct from Istream
                TrackedParcel(Istream& is)
                :
                    tracked_(false),
                    inPatchId_(-1),
                    storePositions_(false),
                    t0_(0.0),
                    initialPosition_(vector::zero),
                    currentPosition_(vector::zero),
                    distanceTravelled_(vector::zero),
                    msd_(vector::zero)//,
                    //parcelTrajectory_()
                {
                    Info << "Construct from Istream obj" << endl;
                    if (is.format() == IOstream::ASCII)
                    {
                        tracked_ = readBool(is);
                        inPatchId_ = readLabel(is);
                        storePositions_ = readBool(is);
                        t0_ = readScalar(is);
                        is >> initialPosition_
                           >> currentPosition_
                           >> distanceTravelled_
                           >> msd_;
                        //is >> parcelTrajectory_;
                    }
                    else
                    {
                        is.read
                        (
                            reinterpret_cast<char*>(&initialPosition_),
                            sizeof(tracked_)
                            + sizeof(inPatchId_)
                            + sizeof(storePositions_)
                            + sizeof(t0_)
                            + sizeof(initialPosition_)
                            //+ sizeof(currentPosition_) // careful
                            //+ sizeof(distanceTravelled_) // careful
                            //+ sizeof(msd_) // careful
                        );

                        is >> currentPosition_
                           >> distanceTravelled_
                           >> msd_;

                        //is>> parcelTrajectory_;
                    }

                    // Check state of Istream
                    is.check("TrackedParcel::TrackedParcel(Istream&)");
                }


            // Destructor

                ~TrackedParcel(){}


            // Member functions

                //- Set the initial parcel info
                void setInitialParcelInfo
                (
                    const label& inPatchId,
                    const scalar& t0,
                    const vector& iniPos
                )
                {
                    inPatchId_ = inPatchId;
                    t0_ = t0;
                    initialPosition_ = iniPos;
                    currentPosition_ = initialPosition_;
                }

                //- Set the initial position of the parcel
                void setInitialParcelPosition
                (
                    const scalar& t0 = 0.0,
                    const vector& iniPos = vector::zero
                )
                {
                    t0_ = t0;
                    initialPosition_ = iniPos;
                    currentPosition_ = initialPosition_;
                }

                //- Update the parcel's trajectory
                void updateParcelTrajectory(const scalar t, const vector& pos)
                {
                    FixedList<scalar, 4> sF(0.0);
                    sF[0] = t;
                    sF[1] = pos[0];
                    sF[2] = pos[1];
                    sF[3] = pos[2];
                    //parcelTrajectory_.append(sF);
                }

                //- Set the complete tracer state (clean N1: used when
                //  restoring an explicit migration record; the per-field
                //  setters only cover the initial-info subset).
                void setMigrationState
                (
                    const bool tracked,
                    const label inPatchId,
                    const bool storePositions,
                    const scalar t0,
                    const vector& initialPosition,
                    const vector& currentPosition,
                    const vector& distanceTravelled,
                    const vector& msd
                )
                {
                    tracked_ = tracked;
                    inPatchId_ = inPatchId;
                    storePositions_ = storePositions;
                    t0_ = t0;
                    initialPosition_ = initialPosition;
                    currentPosition_ = currentPosition;
                    distanceTravelled_ = distanceTravelled;
                    msd_ = msd;
                }

                //- A1 parcel slimming: true if every member still has the
                //  value of a default-constructed TrackedParcel.  A parcel
                //  whose tracer data is in this state is stored as
                //  tracked_ == nullptr (stream and record readers use this
                //  to decide whether an object must be allocated).
                inline bool isDefault() const
                {
                    return
                    (
                        !tracked_
                     && inPatchId_ == -1
                     && !storePositions_
                     && t0_ == 0.0
                     && initialPosition_.x() == 0.0
                     && initialPosition_.y() == 0.0
                     && initialPosition_.z() == 0.0
                     && currentPosition_.x() == 0.0
                     && currentPosition_.y() == 0.0
                     && currentPosition_.z() == 0.0
                     && distanceTravelled_.x() == 0.0
                     && distanceTravelled_.y() == 0.0
                     && distanceTravelled_.z() == 0.0
                     && msd_.x() == 0.0
                     && msd_.y() == 0.0
                     && msd_.z() == 0.0
                    );
                }


            // Access

                //- Return const access to tracked
                inline const bool& tracked() const
                {
                    return tracked_;
                }

                //- Return const access to inPatchId
                inline label inPatchId() const
                {
                    return inPatchId_;
                };

                //- Return const access to storePositions
                inline const bool& storePositions() const
                {
                    return storePositions_;
                }

                //- Return const access to the parcel's initial time
                inline const scalar& initialTime() const
                {
                    return t0_;
                }

                //- Return const access to the parcel's initial position
                inline const vector& initialPosition() const
                {
                    return initialPosition_;
                }

                //- Return const access to the parcel's current position
                inline const vector& currentPosition() const
                {
                    return currentPosition_;
                }

                //- Return const access to the distance travelled by the parcel
                inline scalar distanceTravelled() const
                {
                    return mag(distanceTravelled_);
                }

                //- Return const access to the parcel's mean squared
                //  displacement
                inline scalar meanSquaredDisplacement() const
                {
                    return msd_[0] + msd_[1] + msd_[2];
                }

                //- Return const access to the distance travelled by the parcel
                //  in vector form
                inline const vector& distanceTravelledVector() const
                {
                    return distanceTravelled_;
                }

                //- Return const access to the parcel's mean squared
                //  displacement in vector form
                inline const vector& meanSquaredDisplacementVector() const
                {
                    return msd_;
                }

                //- Return const access to the full parcel's trajectory
                /*inline const DynamicList<FixedList<scalar, 4>>&
                parcelTrajectory() const
                {
                    return parcelTrajectory_;
                }*/


            // Edit

                //- Return access to tracked
                inline bool& tracked()
                {
                    return tracked_;
                }

                //- Return access to inPatchId
                inline label& inPatchId()
                {
                    return inPatchId_;
                };

                //- Return access to storePositions
                inline bool& storePositions()
                {
                    return storePositions_;
                }

                //- Return access to the parcel's initial time
                inline scalar& initialTime()
                {
                    return t0_;
                }

                //- Return access to the parcel's initial position
                inline vector& initialPosition()
                {
                    return initialPosition_;
                }

                //- Return access to the parcel's current position
                inline vector& currentPosition()
                {
                    return currentPosition_;
                }

                //- Update the current position of the parcel
                void updateCurrentPosition(const vector& currentPos)
                {
                    currentPosition_ = currentPos;
                }

                //- Return access to the distance travelled by the parcel in
                //  vector form
                inline vector& distanceTravelledVector()
                {
                    return distanceTravelled_;
                }

                //- Update the distance travelled by the parcel
                void updateDistanceTravelled(const vector& newPos)
                {
                    distanceTravelled_ += newPos - currentPosition_;

                    updateCurrentPosition(newPos);
                }

                //- Update the total distance travelled by the parcel
                void updateTotalDistanceTravelled(const vector& newPos)
                {
                    distanceTravelled_ += vector
                        (
                            mag(newPos[0] - currentPosition_[0]),
                            mag(newPos[1] - currentPosition_[1]),
                            mag(newPos[2] - currentPosition_[2])
                        );

                    updateCurrentPosition(newPos);
                }

                //- Update the distance travelled by the parcel
                void performSpecularReflectionOnDistanceTravelled
                (
                    const vector& nw
                )
                {
                    forAll(nw, dim)
                    {
                        if (mag(nw[dim]) > SMALL)
                        {
                            distanceTravelled_[dim] *= -1;
                        }
                    }
                }

                //- Return access to the parcel's mean squared displacement in
                //  vector form
                inline vector& meanSquaredDisplacementVector()
                {
                    return msd_;
                }

                //- Update the parcel's mean squared displacement
                void updateMeanSquaredDisplacement()
                {
                    msd_ = vector
                        (
                            sqr(distanceTravelled_[0]),
                            sqr(distanceTravelled_[1]),
                            sqr(distanceTravelled_[2])
                        );
                }

                //- Return access to the parcel's full trajectory
                /*inline DynamicList<FixedList<scalar, 4>>& parcelTrajectory()
                {
                    return parcelTrajectory_;
                }*/


            // Operators

                //- Assignment operator
                TrackedParcel& operator=(const TrackedParcel& tP)
                {
                     tracked_ = tP.tracked_;
                     inPatchId_ = tP.inPatchId_;
                     storePositions_ = tP.storePositions_;
                     t0_ = tP.t0_;
                     initialPosition_ = tP.initialPosition_;
                     currentPosition_ = tP.currentPosition_;
                     distanceTravelled_ = tP.distanceTravelled_;
                     msd_ = tP.msd_;
                     //parcelTrajectory_ = tP.parcelTrajectory_;

                     return *this;
                }

                //- Istream operator
                friend Istream& operator>>
                (
                    Istream& is,
                    TrackedParcel& tP
                )
                {
                    if (is.format() == IOstream::ASCII)
                    {
                        tP.tracked_ = readBool(is);
                        tP.inPatchId_ = readLabel(is);
                        tP.storePositions_ = readBool(is);
                        tP.t0_ = readScalar(is);
                        is >> tP.initialPosition_
                           >> tP.currentPosition_
                           >> tP.distanceTravelled_
                           >> tP.msd_;
                        //is >> tP.parcelTrajectory_;
                    }
                    else
                    {
                        // clean N1: member-by-member, symmetric with the
                        // writer.  The old blob started at initialPosition_,
                        // so it read past the object and never transferred
                        // tracked_/inPatchId_/storePositions_/t0_.
                        label trackedL = 0;
                        label storePosL = 0;
                        is.read
                        (
                            reinterpret_cast<char*>(&trackedL),
                            sizeof(trackedL)
                        );
                        is.read
                        (
                            reinterpret_cast<char*>(&tP.inPatchId_),
                            sizeof(tP.inPatchId_)
                        );
                        is.read
                        (
                            reinterpret_cast<char*>(&storePosL),
                            sizeof(storePosL)
                        );
                        is.read
                        (
                            reinterpret_cast<char*>(&tP.t0_),
                            sizeof(tP.t0_)
                        );
                        is >> tP.initialPosition_
                           >> tP.currentPosition_
                           >> tP.distanceTravelled_
                           >> tP.msd_;
                        tP.tracked_ = (trackedL != 0);
                        tP.storePositions_ = (storePosL != 0);
                    }

                    // Check state of Istream
                    is.check
                    (
                        "Foam::Istream& Foam::operator>>"
                        "(Foam::Istream&, Foam::dsmcParcel::TrackedParcel&)"
                    );

                    return is;
                }

                //- Ostream operator
                friend Ostream& operator<<
                (
                    Ostream& os,
                    const TrackedParcel& tP
                )
                {
                    if (os.format() == IOstream::ASCII)
                    {
                        os << tP.tracked_ << token::SPACE
                           << tP.inPatchId_ << token::SPACE
                           << tP.storePositions_ << token::SPACE
                           << tP.t0_ << token::SPACE
                           << tP.initialPosition_ << token::SPACE
                           << tP.currentPosition_ << token::SPACE
                           << tP.distanceTravelled_ << token::SPACE
                           << tP.msd_ //<< token::SPACE
                           /*<< tP.parcelTrajectory_*/;
                    }
                    else
                    {
                        // clean N1: member-by-member, symmetric with the
                        // reader (see operator>>).
                        const label trackedL = tP.tracked_ ? 1 : 0;
                        const label storePosL = tP.storePositions_ ? 1 : 0;
                        os.write
                        (
                            reinterpret_cast<const char*>(&trackedL),
                            sizeof(trackedL)
                        );
                        os.write
                        (
                            reinterpret_cast<const char*>(&tP.inPatchId_),
                            sizeof(tP.inPatchId_)
                        );
                        os.write
                        (
                            reinterpret_cast<const char*>(&storePosL),
                            sizeof(storePosL)
                        );
                        os.write
                        (
                            reinterpret_cast<const char*>(&tP.t0_),
                            sizeof(tP.t0_)
                        );
                        os << tP.initialPosition_
                           << tP.currentPosition_
                           << tP.distanceTravelled_
                           << tP.msd_;
                    }

                    // Check state of Ostream
                    os.check
                    (
                        "Foam::Ostream& Foam::operator<<"
                        "(Foam::Ostream&, const Foam::dsmcParcel::TrackedParcel&)"
                    );

                    return os;
                }
    };


    //- Class used to pass kinematic tracking data to the trackToFace function
    class trackingData
    :
        public particle::TrackingData<dsmcCloud>
    {
        // Private data



    public:

        dsmcFastRng moveRng;
        bool fastRng;
        bool moveDetailProfile;
        label moveParcels;
        label moveTrackCalls;
        label moveSameTetNoFaceHits;
        label moveInternalTetNoFaceHits;
        label moveFaceHits;
        label moveProcessorHits;
        label moveCyclicHits;
        label movePatchHits;
        label moveStuckHits;
        scalar moveTrackWallTime;
        scalar moveTrackerWallTime;
        scalar moveBoundaryWallTime;

        // Worklog dlb_further_opt.md §11.6: per-track accounting split by
        // whether the parcel's cell touches a boundary face (nearWall) or
        // is interior.  Isolates the "near-wall trackToFace calls are more
        // expensive" mechanism from the crossing-rate mechanism.  The
        // nearWall flag table lives in dsmcCloud.C (file-static, lazily
        // built) and is passed as a pointer; null disables the split.
        const boolList* nearWallCells;
        label moveWallCellTrackCalls;
        label moveInteriorTrackCalls;
        scalar moveWallCellTrackWallTime;
        scalar moveInteriorTrackWallTime;

        // dlb_offload.md P0/P1 observe-only probe.  Per-thread counters
        // attributing each particle's whole move work (trackToFace calls,
        // boundary events) to its starting-cell distance bucket, plus an
        // exact per-particle safety screen against boundary reachability.
        // All zero-cost when offloadProbeOn is false.  Buckets are linear
        // in the per-cell conservative clearance (dist - circumradius);
        // the safe decision itself is exact per particle:
        // safeDist > 2*|U|*dt (squared comparison, no sqrt).
        static const label offloadNBuckets;
        bool offloadProbeOn;
        label offloadCurBucket;
        bool offloadCurSafe;
        label offHistP[12];
        label offHistT[12];
        label offHistB[12];
        label offSafeP;
        label offSafeT;
        label offSafeB;
        scalar offMaxMagSqrU;

        //- Zero probe counters and arm/disarm per-thread collection
        void offloadProbeInit(bool observeOn);

        //- Attribute the particle being moved: distance bucket of its
        //  starting cell, exact per-particle safe screen, speed max
        void offloadBeginParticle(label celli, scalar magSqrU, scalar dtCell);

        //- One trackToFace call charged to the starting bucket
        inline void offloadTrackEvent()
        {
            if (offloadProbeOn)
            {
                ++offHistT[offloadCurBucket];
                if (offloadCurSafe)
                {
                    ++offSafeT;
                }
            }
        }

        //- One boundary-model event charged to the starting bucket
        inline void offloadBoundaryEvent()
        {
            if (offloadProbeOn)
            {
                ++offHistB[offloadCurBucket];
                if (offloadCurSafe)
                {
                    ++offSafeB;
                }
            }
        }

        //- Merge a thread-local trackingData into the master one
        void offloadProbeAccumulate(const trackingData& other);

        // Constructors

            //- Construct from components
            trackingData(dsmcCloud& cloud)
            :
                particle::TrackingData<dsmcCloud>(cloud),
                moveRng(1),
                fastRng(false),
                moveDetailProfile(false),
                moveParcels(0),
                moveTrackCalls(0),
                moveSameTetNoFaceHits(0),
                moveInternalTetNoFaceHits(0),
                moveFaceHits(0),
                moveProcessorHits(0),
                moveCyclicHits(0),
                movePatchHits(0),
                moveStuckHits(0),
                moveTrackWallTime(0.0),
                moveTrackerWallTime(0.0),
                moveBoundaryWallTime(0.0),
                nearWallCells(nullptr),
                moveWallCellTrackCalls(0),
                moveInteriorTrackCalls(0),
                moveWallCellTrackWallTime(0.0),
                moveInteriorTrackWallTime(0.0),
                offloadProbeOn(false),
                offloadCurBucket(-1),
                offloadCurSafe(false),
                offHistP(),
                offHistT(),
                offHistB(),
                offSafeP(0),
                offSafeT(0),
                offSafeB(0),
                offMaxMagSqrU(0.0)
            {}

    };


protected:

    // Protected member data

        // Parcel properties

            //- Velocity of Parcel [m/s]
            vector U_;

            //- Rotational energy of the Parcel [J]
            scalar ERot_;

            int16_t ELevel_, typeId_, newParcel_, classification_;

            struct ColdData
            {
                std::unique_ptr<TrackedParcel> tracked;
                std::unique_ptr<StuckParcel> stuck;
                labelList vibOverflow;
                label wide[4]{};
                scalar rwf = 1.0;
                bool extended = false;
                void updateExtended();
                ColdData();
                ColdData(const ColdData&);
                ~ColdData();
            };
            ColdData* cold_ = nullptr;
            uint16_t vibInline_[4]{UINT16_MAX, UINT16_MAX, UINT16_MAX, UINT16_MAX};

            ColdData& ensureCold()
            {
                if (!cold_) cold_ = new ColdData;
                return *cold_;
            }
            void releaseEmptyCold();
            void setInteger(int16_t& slot, label index, label value);
            bool vibEscaped() const
            {
                return vibInline_[0] == UINT16_MAX && vibInline_[1] == 0
                    && vibInline_[2] == UINT16_MAX && vibInline_[3] == UINT16_MAX;
            }


public:

    //- Runtime type information
//     TypeName("dsmcParcel");

    friend class Cloud<dsmcParcel>;


    // Constructors

        //- Construct from components
        inline dsmcParcel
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
        );

        //- Skeleton parcel from position and cell for filtered initial
        //  reads; tet data located on demand, field data assigned later
        //  (readFieldsFiltered)
        dsmcParcel
        (
            const polyMesh& mesh,
            const vector& position,
            const label cellI,
            const bool doCellFacePt
        );

        //- Construct from Istream
        /*dsmcParcel
          (
             const Cloud<dsmcParcel>& c,
             Istream& is,
             bool readFields = true
          );*/

        dsmcParcel
        (
            const polyMesh& mesh,
            Istream& is,
            bool readFields = true
        );

        //- Construct and return a clone
        autoPtr<dsmcParcel> clone() const
        {
            return autoPtr<dsmcParcel>(new dsmcParcel(*this));
        }

        //- Copy constructor
        dsmcParcel
        (
            const dsmcParcel& dP
        )
        :
            particle(dP),
            U_(dP.U_),
            ERot_(dP.ERot_),
            ELevel_(dP.ELevel_),
            typeId_(dP.typeId_),
            newParcel_(dP.newParcel_),
            classification_(dP.classification_),
            cold_(dP.cold_ ? new ColdData(*dP.cold_) : nullptr)
        {
            std::copy_n(dP.vibInline_, 4, vibInline_);
        }

        ~dsmcParcel() { delete cold_; }

        bool hasTracked() const { return cold_ && cold_->tracked; }
        bool canPackFlat() const { return !hasTracked() && isFree() && nVibLevels() <= 4; }
        static long long coldAllocs();
        static bool hasColdParcels();
        static long long extendedColdCount();
        labelList decodedVibLevels() const;
        void fillVibLevels(label value);
        void setVibLevel(label mode, label value);

        //- Factory class to read-construct particles used for
        //  parallel transfer
        class iNew
        {
            const polyMesh& mesh_;

        public:

            iNew(const polyMesh& mesh)
            :
                mesh_(mesh)
            {}

            autoPtr<dsmcParcel> operator()(Istream& is) const
            {
                return autoPtr<dsmcParcel>(new dsmcParcel(mesh_, is, true));
            }
        };


    //- M6: class-level allocation through a slab arena.  Every
    //  construction/destruction of dsmcParcel (cloud fill, boundary
    //  injection, reactions, MPI transfer, checkpoint restore) routes
    //  through these two functions, so the call sites stay untouched.
    //  The arena hands out fixed-size slots from large blocks, removing
    //  the per-parcel malloc header and fragmentation overhead.
    static void* operator new(size_t sz);
    static void* operator new(size_t, void* ptr) noexcept;
    static void operator delete(void* ptr) noexcept;
    static void operator delete(void* ptr, size_t) noexcept;

    // Member Functions

        // Access

            //- Return const access to type id
            inline label typeId() const;

            //- Return const access to velocity
            inline const vector& U() const;

            //- Return const access to radial weight
            inline scalar RWF() const;

            //- Return const access to rotational energy
            inline const scalar& ERot() const;

            //- Return const access to electronic energy
            inline label ELevel() const;

            //- Return const access to new parcel
            inline label newParcel() const;

            //- Return const access to the TrackedParcel object pointed by
            //  tracked_.  A parcel without a TrackedParcel (tracked_ ==
            //  nullptr) returns a static default-constructed object (the
            //  state of an untracked parcel), so read-only callers need no
            //  null check.
            inline const TrackedParcel& tracked() const;

            //- Return true if the parcel carries a TrackedParcel object whose
            //  tracked flag is set (tracked_ && tracked_->tracked())
            inline bool isTracked() const;

            //- Return const access to parcel classification
            //  see Santos W.F., Physical and computational
            //  aspects of shock waves over power-law leading edges,
            //  Physics of Fluids, 20, 016101, 2008
            inline label classification() const;

            //- Return const access to the StuckParcel object pointed by
            //  stuck_
            inline const StuckParcel& stuck() const;

            //- Return the state of the stuck_ pointer
            //  True if active, false otherwise
            inline bool isStuck() const;

            //- Return the state of the stuck_ pointer
            //  False if active, true otherwise
            inline bool isFree() const;

            //- Return the vibrational energy levels of the parcel as a
            //  non-owning view (valid while the parcel lives and its mode
            //  count is not changed); [i], size() and forAll work as on a
            //  labelList.  Elements written through the non-const view must
            //  stay >= 0 (a negative entry would end the list).
            inline VibView vibLevel() const;

            //- Number of vibrational modes the parcel carries
            inline label nVibLevels() const;


        // Edit

            //- Return non-const access to typeId
            inline void setTypeId(label value);

            //- Return access to velocity
            inline vector& U();

            //- Return non-const access to radial weight
            inline void setRWF(const scalar value);

            //- Return access to rotational energy
            inline scalar& ERot();

            //- Return access to electronic energy
            inline void setELevel(label value);

            //- Return access to new parcel
            inline void setNewParcel(label value);

            //- Return access to the TrackedParcel object.  FatalError if the
            //  parcel has none (tracked_ == nullptr): there is deliberately
            //  no implicit allocation, call setTracked(...) first.  The
            //  defaulted arguments carry the caller's file and line into
            //  the error message.
            inline TrackedParcel& tracked
            (
                const char* callerFile = __builtin_FILE(),
                const int callerLine = __builtin_LINE()
            );

            //- Construct the TrackedParcel object pointed by tracked_
            //  (a previous object is released; the new one is built first,
            //  so arguments may refer to the old object)
            inline void setTracked();

            inline void setTracked
            (
                const bool& tracked,
                const label& inPatchId,
                const scalar& initialTime,
                const vector& initialPosition
            );

            inline void setTracked
            (
                const bool& tracked,
                const label& inPatchId,
                const bool& storePositions,
                const scalar& initialTime,
                const vector& initialPosition
            );

            inline void setTracked
            (
                const bool& tracked,
                const label& inPatchId,
                const scalar& initialTime,
                const vector& initialPosition,
                const vector& distanceTravelled
            );

            inline void setTracked
            (
                const bool& tracked,
                const label& inPatchId,
                const bool& storePositions,
                const scalar& initialTime,
                const vector& initialPosition,
                const vector& distanceTravelled/*,
                const DynamicList<FixedList<scalar, 4>>& parcelTrajectory*/
            );

            //- Delete the TrackedParcel object and set the pointer to NULL
            inline void deleteTracked();

            //- Return access to parcel classification
            //  see Santos W.F., Physical and computational
            //  aspects of shock waves over power-law leading edges,
            //  Physics of Fluids, 20, 016101, 2008
            inline void setClassification(label value);

            //- Return access to the StuckParcel object
            inline StuckParcel& stuck();

            //- Construct the StuckParcel object pointed by stuck_
            inline void setStuck();

            inline void setStuck
            (
                const scalarField& wallTemperature,
                const vectorField& wallVectors
            );

            //- Delete the StuckParcel pointer and set it to NULL
            inline void deleteStuck();

            //- Return a non-owning, writable view of the vibrational levels
            

            //- Replace the vibrational levels (count and values), exactly as
            //  the assignment of a labelList did.  FatalError if the list
            //  holds more than maxVibModes entries or a negative level.
            inline void setVibLevel(const UList<label>& levels);

            //- Resize to n modes, as labelList::setSize(n, fill): the first
            //  min(old, n) levels are kept, new ones are set to fill.
            //  FatalError if n is negative or above maxVibModes, or if the
            //  fill value is negative.
            inline void setVibLevelSize(const label n, const label fill = 0);

            //- FatalError for an unstorable vibrational level set
            //  (called by the setters above)
            static void vibLevelFatal(const char* what, const label value);


        // Main calculation loop

            // Tracking

                //- Move the parcel
                bool move(trackingData& td, const scalar trackTime);


        // Patch interactions

            //- Overridable function to handle the particle hitting a patch
            //  Executed before other patch-hitting functions
            //  template<class trackData>
            //  Patch interactions

            bool hitPatch
            (
                const polyPatch&,
                trackingData& td,
                const label patchI,
                const scalar trackFraction,
                const tetIndices& tetIs
            );

            //- Overridable function to handle the particle hitting a processorPatch
            void hitProcessorPatch
            (
                const processorPolyPatch&,
                trackingData& td
            );

            //- Overridable function to handle the particle hitting a wallPatch
            void hitWallPatch
            (
                const wallPolyPatch&,
                trackingData& td,
                const tetIndices&
            );

            //- Overridable function to handle the particle hitting a polyPatch
            void hitPatch
            (
                const polyPatch&,
                trackingData& td
            );


        // Particle properties

            //- Transform the physical properties of the particle
            //  according to the given transformation tensor
            void transformProperties(const tensor& T);

            //- Transform the physical properties of the particle
            //  according to the given separation vector
            void transformProperties(const vector& separation);

            //- Relocate a stuck parcel
            //  This is necessary after the mesh changed. In parallel the mesh
            //  on each processor also changes after dynamic load balancing.
            //  After such a change the saved patch and patch face of a stuck
            //  parcel will not be valid anymore. This function finds the patch
            //  and face in the new mesh. Returns true if a new patch/face was
            //  found and allocated, false otherwise.
            bool relocateStuckParcel(const polyMesh& mesh);


        // I-O

            //- Fast binary write for migration (clean N1: explicit,
            //  versioned, fixed-layout record; see writeBinaryFast in
            //  dsmcParcel.C).  The stream operator<< is NOT used here.
            void writeBinaryFast(Ostream& os) const;

            //- Read one record written by writeBinaryFast.  The caller
            //  owns the returned parcel.
            static dsmcParcel* readTransferRecord
            (
                const polyMesh& mesh,
                Istream& is
            );

            struct TransferData
            {
                scalar position[3];
                label celli;
                label tetFacei;
                label tetPti;
                scalar U[3];
                scalar RWF;
                scalar ERot;
                label ELevel;
                label typeId;
                label newParcel;
                label classification;
                label nVibModes;
                label vibLevel[maxVibModes];
            };

            void packTransfer(TransferData& td) const;

            static dsmcParcel* unpackTransfer
            (
                const polyMesh& mesh,
                const TransferData& td
            );

            // H6: field-by-field verification of the flat transfer record.
            // When enabled, the first `limit` packTransfer() calls on this
            // rank immediately unpack the record and compare every carried
            // field; a mismatch is a fatal error naming the first field
            // that differs.  This is a verification switch (default off):
            // it costs one parcel construction per checked record.
            static void verifyTransferRoundTrip
            (
                const bool enabled,
                const label limit
            );

            //- Per-rank counters for the H6 round-trip verification.
            static void transferRoundTripStats
            (
                label& nVerified,
                label& nMismatch
            );

            //- Compare every field a transfer is required to preserve
            //  (topology, velocity, weights, internal energy, species,
            //  vibrational state, stuck/tracked state).  Returns the number
            //  of differences and fills the first mismatching field name
            //  and values.  Quantities that TransferData does not carry
            //  (origProc_/origId_) are excluded — they are re-assigned when
            //  the parcel is inserted (see the state contract).
            static label compareTransferFields
            (
                const dsmcParcel& a,
                const dsmcParcel& b,
                const char*& firstName,
                scalar& firstA,
                scalar& firstB
            );

            // §36.3/§36.4: real allocation counters for the unpack/rebuild
            // path.  The per-thread magazine batches arena traffic, so the
            // magazine refill is the allocation event; these are counted
            // outside the arena lock (see dsmcParcel.C):
            //   unpackAllocCount          — arena slots handed out (parcel
            //                               constructions, magazine-batched)
            //   unpackMagazineRefillCount — magazine refills (arena locks)
            //   unpackArenaBlockCount     — arena block mallocs (::malloc)
            //   unpackArenaInUse          — live slots at report time
            //   unpackVibReallocCount     — vibScratch growths in unpack (A2: always 0)
            //   unpackVibMaxModes         — largest vib-mode vector in unpack
            static label unpackAllocCount();
            static label unpackMagazineRefillCount();
            static label unpackArenaBlockCount();
            static label unpackArenaInUse();

            //- mem22v: slots in use of the StuckParcel arena (serial point)
            static label stuckArenaInUse();
            static label unpackVibReallocCount();
            static label unpackVibMaxModes();

            // memory_opt.md 22b.C: arena block statistics (serial point
            // only, no thread may be inside the arena) and the optional
            // return of completely free blocks after a DLB repartition.
            static void arenaMeasure(dsmcArenaStats& st);
            static void arenaTrim
            (
                const double retainFraction,
                dsmcArenaStats& st
            );
            static void setArenaMmapBlocks(const bool on);

            //- A1: bytes of one arena block (slot size * slots per block),
            //  so that reports need not repeat the constants
            static long long arenaBlockBytes();
            static void arenaBlockSpans
            (
                std::vector<std::pair<std::uintptr_t, std::uintptr_t>>& spans
            );

            //- A1: the object returned by the const tracked() accessor of a
            //  parcel without a TrackedParcel (built on first use)
            static const TrackedParcel& defaultTracked();

            //- A1: FatalError for tracked() on a parcel without a
            //  TrackedParcel; reports the caller's file and line (does not
            //  return: abort(FatalError) exits or throws)
            void trackedNullFatal
            (
                const char* callerFile,
                const int callerLine
            ) const;

            // memory_opt.md 22.3 F (serial point only): compaction of the
            // arena after a DLB.  arenaCompactPlan returns every thread
            // magazine to the arena, then selects the blocks to empty;
            // arenaCompactCommit restricts the free list to the other
            // blocks and hands out nTargets slots (false: nothing changed);
            // arenaCompactRelease gives the old slots back (the ordinary
            // arenaTrim then returns the emptied blocks).
            static void arenaCompactPlan
            (
                const double retainFraction,
                dsmcArenaCompactPlan& plan
            );
            static bool arenaCompactCommit
            (
                const dsmcArenaCompactPlan& plan,
                const long long nTargets,
                void** targets
            );
            static void arenaCompactRelease
            (
                void* const* oldSlots,
                const long long n
            );

            // mem22o: fast compaction.  The set of slots in use is taken
            // from the parcel pointers (a parallel pass over the flat
            // occupancy array) instead of walking the 10^7-entry free list;
            // arenaCompactAssign hands out target slots from that map and
            // arenaCompactFinish rebuilds the (short) free list, unmaps the
            // emptied blocks and so replaces the former commit / release /
            // trim steps.  The arena is untouched unless arenaCompactAssign
            // succeeds.  PlanFast returns false (reason in why) when the
            // parcel array does not describe exactly the slots in use.
            static bool arenaCompactPlanFast
            (
                const double retainFraction,
                dsmcArenaCompactPlan& plan,
                const void* const* parcelPtrs,
                const long long nParcels,
                const long long vmaNow,
                const long long vmaLimit,
                const bool verifyFreeList,
                const char*& why
            );
            static bool arenaCompactAssign
            (
                const dsmcArenaCompactPlan& plan,
                const long long nTargets,
                void** targets
            );

            // batchcompact 27.7: the fast plan over several pointer arrays
            // (retainExtraSlots is added to the retained free slots,
            // maxEvacParcels > 0 bounds the number of parcels that the
            // selected blocks may hold, i.e. the copy work and the
            // transient memory of one compaction)
            static bool arenaCompactPlanFastSpans
            (
                const double retainFraction,
                const long long retainExtraSlots,
                const long long maxEvacParcels,
                dsmcArenaCompactPlan& plan,
                const dsmcParcelSpan* spans,
                const int nSpans,
                const long long vmaNow,
                const long long vmaLimit,
                const bool verifyFreeList,
                const char*& why
            );

            //- batchcompact 27.7: free slots of the arena (blocks times
            //  slots per block minus slots in use; the slots cached in the
            //  thread magazines count as in use) and the slot capacity;
            //  lock-free reads, valid at a serial point
            static long long arenaFreeSlotsApprox();
            static long long arenaSlotCapacity();

            static bool arenaCompactFinish
            (
                const dsmcArenaCompactPlan& plan,
                const long long nMoved,
                dsmcArenaStats& st,
                const bool verify
            );

            static void readFields(Cloud<dsmcParcel>& c);

            //- Read the cloud fields for a filtered initial read: the
            //  positions stage (see IOPosition::readDataFiltered) kept
            //  only parcels with file indices 'keep' out of 'nFull'
            //  total entries; every field is read in full from file and
            //  remapped through 'keep' before assignment.
            static void readFieldsFiltered
            (
                Cloud<dsmcParcel>& c,
                const labelList& keep,
                const label nFull
            );

            static void writeFields(const Cloud<dsmcParcel>& c);
            static void removeRadialWeight(const fileName& path);


    // Operators

        //- Assignment operator
        dsmcParcel& operator=(const dsmcParcel& dP)
        {
            if (this == &dP) return *this;
            std::unique_ptr<ColdData> replacement(dP.cold_ ? new ColdData(*dP.cold_) : nullptr);
            particle::operator=(dP);
            U_ = dP.U_;
            ERot_ = dP.ERot_;
            ELevel_ = dP.ELevel_;
            typeId_ = dP.typeId_;
            newParcel_ = dP.newParcel_;
            classification_ = dP.classification_;
            std::copy_n(dP.vibInline_, 4, vibInline_);
            delete cold_;
            cold_ = replacement.release();
            return *this;
        }


    // Friend Operators

        //- Ostream operator
        friend Ostream& operator<<
        (
            Ostream&,
            const dsmcParcel&
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "dsmcParcelI.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
