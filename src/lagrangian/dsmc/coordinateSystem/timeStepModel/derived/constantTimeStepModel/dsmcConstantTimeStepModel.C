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
    dsmcConstantTimeStepModel

Description

\*----------------------------------------------------------------------------*/

#include "addToRunTimeSelectionTable.H"
#include "dsmcMasterInfo.H"
#include "dsmcConstantTimeStepModel.H"
#include "dsmcCloud.H"
#include "functionObjectList.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(dsmcConstantTimeStepModel, 0);

    addToRunTimeSelectionTable
    (
        dsmcTimeStepModel,
        dsmcConstantTimeStepModel,
        fvMesh
    );

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

namespace
{
bool scalarNParticles(const Time& time, const dsmcCloud& cloud)
{
    const dictionary& dict = time.controlDict();
    if (!dict.lookupOrDefault<bool>("dsmcConstantNParticlesScalar", false)) return false;
    const char* reason = nullptr;
    if (cloud.particleProperties().lookupOrDefault<word>("coordinateSystem", "dsmcCartesian")
        != "dsmcCartesian") reason = "coordinate_system";
    else if (time.runTimeModifiable()) reason = "runtime_modifiable";
    else if (dict.found("libs") && !fileNameList(dict.lookup("libs")).empty()) reason = "libs";
    else if (!time.functionObjects().empty() || (dict.found("functions") &&
        (!dict.isDict("functions") || !dict.subDict("functions").empty()))) reason = "functions";
    Info<< "sec34_p3_4d1: materialized=" << (reason ? 1 : 0)
        << " reason=" << (reason ? reason : "constant_cartesian") << endl;
    return !reason;
}
}

//- Constructor
dsmcConstantTimeStepModel::dsmcConstantTimeStepModel
(
    Time& t,
    const polyMesh& mesh,
    dsmcCloud& cloud
)
:
    dsmcTimeStepModel(t, mesh, cloud, scalarNParticles(t, cloud))
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

dsmcConstantTimeStepModel::~dsmcConstantTimeStepModel()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void dsmcConstantTimeStepModel::checkTimeStepModelInputs()
{
    writeTimeStepModelInfo();
}


void dsmcConstantTimeStepModel::update()
{}


void dsmcConstantTimeStepModel::writeTimeStepModelInfo() const
{
    if (Foam::dsmcIsPrintingRank())
    {
        Info<< "Constant time-step model:" << nl
            << "- time-step [sec]" << tab << deltaTValue() << nl
            << endl;
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
