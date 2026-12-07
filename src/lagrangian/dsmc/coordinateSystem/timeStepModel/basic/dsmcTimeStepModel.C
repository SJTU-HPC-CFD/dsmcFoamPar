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
    dsmcTimeStepModel

Description

\*----------------------------------------------------------------------------*/

#include "dsmcTimeStepModel.H"
#include "dsmcMasterInfo.H"
#include "dsmcCloud.H"
#ifdef _OPENMP
#include <omp.h>
#endif

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

    defineTypeNameAndDebug(dsmcTimeStepModel, 0);
    defineRunTimeSelectionTable(dsmcTimeStepModel, fvMesh);
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::dsmcTimeStepModel::initialisenParticles(const scalar value)
{
    constantNParticles_ = value;
    if (!nParticlesField_.valid()) return;
    volScalarField& nParticles_ = nParticlesField_();
    forAll(nParticles_, celli)
    {
        nParticles_[celli] = value;
    }

    forAll(nParticles_.boundaryField(), patchi)
    {
        forAll(nParticles_.boundaryField()[patchi], facei)
        {
            nParticles_.boundaryFieldRef()[patchi][facei] = value;
        }
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

//- Constructor
Foam::dsmcTimeStepModel::dsmcTimeStepModel
(
    Time& t,
    const polyMesh& mesh,
    dsmcCloud& cloud
)
:
    dsmcTimeStepModel(t, mesh, cloud, false)
{}

Foam::dsmcTimeStepModel::dsmcTimeStepModel
(
    Time&, const polyMesh& mesh, dsmcCloud&, bool scalarMode
)
:
    mesh_(refCast<const fvMesh>(mesh)),
    constantNParticles_(1),
    nParticlesField_(nullptr)
{
    if (!scalarMode) materializeNParticles(false);
}

Foam::volScalarField& Foam::dsmcTimeStepModel::materializeNParticles(bool explicitRequest) const
{
    if (!nParticlesField_.valid())
    {
#ifdef _OPENMP
        if (omp_in_parallel())
            FatalErrorInFunction << "First nParticles field request requires a serial entry"
                << exit(FatalError);
#endif
        nParticlesField_.reset(new volScalarField
        (
            IOobject("nParticles", mesh_.time().timeName(), mesh_,
                IOobject::NO_READ, IOobject::NO_WRITE),
            mesh_, dimensionedScalar("nParticles", dimless, constantNParticles_)
        ));
        if (!explicitRequest) return nParticlesField_();
        Info<< "sec34_p3_4d1: materialized=1 reason=explicit_field" << endl;
        // Match initialisenParticles on every patch type, including coupled patches.
        auto& boundary = nParticlesField_().boundaryFieldRef();
        forAll(boundary, patchi)
            forAll(boundary[patchi], facei) boundary[patchi][facei] = constantNParticles_;
    }
    return nParticlesField_();
}

// * * * * * * * * * * * * * * * * Selector  * * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::dsmcTimeStepModel>
Foam::dsmcTimeStepModel::New
(
    Time& t,
    const polyMesh& mesh,
    dsmcCloud& cloud
)
{
    word timeStepModel =
        cloud.particleProperties().lookupOrDefault<word>
        (
            "timeStepModel",
            "constant"
        );

    timeStepModel = "dsmc" + static_cast<word>(std::toupper(timeStepModel[0]))
        + timeStepModel.substr(1) + "TimeStepModel";

    if (Foam::dsmcIsPrintingRank())
    {
        Info<< "Selecting the time-step model:" << tab << timeStepModel
            << "\n" << endl;
    }

    fvMeshConstructorTable::iterator cstrIter =
        fvMeshConstructorTablePtr_->find(timeStepModel);

    if (cstrIter == fvMeshConstructorTablePtr_->end())
    {
        FatalErrorIn
        (
            "dsmcTimeStepModel::New(Time&, const polyMesh&, dsmcCloud&)"
        )   << "Unknown time-step model type "
            << timeStepModel << endl << endl
            << "Valid time-step model types are : " << endl
            << fvMeshConstructorTablePtr_->toc()
            << exit(FatalError);
    }

    return autoPtr<dsmcTimeStepModel>(cstrIter()(t, mesh, cloud));
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::dsmcTimeStepModel::~dsmcTimeStepModel()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //





// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
