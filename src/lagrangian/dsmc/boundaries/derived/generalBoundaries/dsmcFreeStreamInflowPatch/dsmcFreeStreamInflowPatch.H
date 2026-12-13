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
    dsmcFreeStreamInflowPatch

Description

    Fully deletion boundary patch: atomisticMolecules get deleted instantly upon
    collision with a face on the boundary. (aka vacuum boundary condition)

    Selective deletion of one specie is possible. Other species get
    specularly reflected.

SourceFiles
    dsmcFreeStreamInflowPatch.C


\*---------------------------------------------------------------------------*/

#ifndef dsmcFreeStreamInflowPatch_H
#define dsmcFreeStreamInflowPatch_H

#include <cstdint>
#include "dsmcGeneralBoundary.H"
#include "vector.H"
#include "polyMesh.H"
#include "volFields.H"
#include "dsmcCloud.H"
#include "distribution.H"
#include "PtrList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class dsmcFreeStreamInflowPatch Declaration
\*---------------------------------------------------------------------------*/

class dsmcFreeStreamInflowPatch
:
	public dsmcGeneralBoundary
{

private:

    // Private data
        dictionary propsDict_;

        labelList typeIds_;

        // Boundary temperatures
        scalar translationalTemperature_;
        scalar rotationalTemperature_;
        scalar vibrationalTemperature_;
        scalar electronicTemperature_;


        // list of number densities corresponding to the type Ids
        scalarField numberDensities_;

        // list of species
        List <scalarField> accumulatedParcelsToInsert_;

        // Flux is independent of owner and RWF. These are the inputs
        // common to every evaluation of Bird 4.22 on this patch.
        bool fluxValid_ = false;
        scalar fluxDt_ = 0, fluxWeight_ = 0, fluxTemperature_ = 0;
        vector fluxVelocity_ = vector::zero;
        labelList fluxTypes_;
        scalarField fluxMass_, fluxDensities_;
        std::uint64_t fluxGeometry_ = 0;
        List<scalarField> stepFlux_;
        bool prepareFluxCache();

        bool parallelInflow_;
        bool batchCommit_;
        bool bulkAllocate_;
        bool profileParallelPhases_;
        PtrList<Random> workerRandom_;
        unsigned long long calls_ = 0, hits_ = 0;
        unsigned long long parcels_ = 0, parallelParcels_ = 0;
        double generateSeconds_ = 0, commitSeconds_ = 0, totalSeconds_ = 0;
        unsigned long long batchHits_ = 0, batches_ = 0, batchParcels_ = 0;
        unsigned long long fullBatches_ = 0, fallbackBatches_ = 0;
        label maxBatch_ = 0;
        double prepareSeconds_ = 0, constructSeconds_ = 0, publishSeconds_ = 0;
        double fallbackSeconds_ = 0;
        unsigned long long bulkBatches_ = 0, bulkParcels_ = 0;
        unsigned long long bulkRefills_ = 0, indexedRefills_ = 0;
        double allocateSeconds_ = 0;

        void setProperties();

public:

    //- Runtime type information
    TypeName("dsmcFreeStreamInflowPatch");

    // Constructors

    //- Construct from components
    dsmcFreeStreamInflowPatch
    (
        Time& t,
        const polyMesh& mesh,
        dsmcCloud& cloud,
        const dictionary& dict
    );

// Destructor

    ~dsmcFreeStreamInflowPatch();


// Member Functions

    void initialConfiguration();

    //- calculate any required properties
    void calculateProperties();

    //- control the mols
    void controlParcelsBeforeMove();
    void controlParcelsBeforeCollisions();
    void controlParcelsAfterCollisions();

    //- output data
    void output
    (
        const fileName& fixedPathName,
        const fileName& timePath
    );

    //- update properties from a modified dictionary
    void updateProperties(const dictionary&);

    //reset fields if mesh has changed
    void setNewBoundaryFields();



        // Access





};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
