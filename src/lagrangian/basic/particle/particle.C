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

#include "cloudCellFaces.H"
#include "DynamicList.H"
#include "polyMeshTetDecomposition.H"
#include "Time.H"
#include <cstring>
#include <unistd.h>
#include <cstdio>
#include "particle.H"
#include "transform.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

Foam::label Foam::particle::particleCount_ = 0;

const Foam::scalar Foam::particle::trackingCorrectionTol = 1e-5;

const Foam::scalar Foam::particle::lambdaDistanceToleranceCoeff = 1e3*SMALL;

const Foam::scalar Foam::particle::minStepFractionTol = 1e5*SMALL;

namespace Foam
{
    defineTypeNameAndDebug(particle, 0);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::particle::particle
(
    const polyMesh& mesh,
    const vector& position,
    const label cellI,
    const label tetFaceI,
    const label tetPtI
)
:
    mesh_(mesh),
    position_(position),
    cellI_(cellI),
    faceI_(-1),
    stepFraction_(0.0),
    tetFaceI_(tetFaceI),
    tetPtI_(tetPtI),
    origProc_(Pstream::myProcNo()),
    origId_(getNewParticleID())
{}


Foam::particle::particle
(
    const polyMesh& mesh,
    const vector& position,
    const label cellI,
    bool doCellFacePt
)
:
    mesh_(mesh),
    position_(position),
    cellI_(cellI),
    faceI_(-1),
    stepFraction_(0.0),
    tetFaceI_(-1),
    tetPtI_(-1),
    origProc_(Pstream::myProcNo()),
    origId_(getNewParticleID())
{
    if (doCellFacePt)
    {
        //initCellFacePt();
        initCellFacePtOrDeleteLostParticle(); // NEW VINCENT
    }
}


Foam::particle::particle(const particle& p)
:
    mesh_(p.mesh_),
    position_(p.position_),
    cellI_(p.cellI_),
    faceI_(p.faceI_),
    stepFraction_(p.stepFraction_),
    tetFaceI_(p.tetFaceI_),
    tetPtI_(p.tetPtI_),
    origProc_(p.origProc_),
    origId_(p.origId_)
{}


Foam::particle::particle(const particle& p, const polyMesh& mesh)
:
    mesh_(mesh),
    position_(p.position_),
    cellI_(p.cellI_),
    faceI_(p.faceI_),
    stepFraction_(p.stepFraction_),
    tetFaceI_(p.tetFaceI_),
    tetPtI_(p.tetPtI_),
    origProc_(p.origProc_),
    origId_(p.origId_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::particle::transformProperties(const tensor&)
{}


void Foam::particle::transformProperties(const vector&)
{}


Foam::scalar Foam::particle::wallImpactDistance(const vector&) const
{
    Info<< "particle::wallImpactDistance" << endl;

    return 0.0;
}


// * * * * * * * * * * * * * * Friend Operators * * * * * * * * * * * * * * //

bool Foam::operator==(const particle& pA, const particle& pB)
{
    return (pA.origProc() == pB.origProc() && pA.origId() == pB.origId());
}


bool Foam::operator!=(const particle& pA, const particle& pB)
{
    return !(pA == pB);
}

// ************************************************************************* //

namespace Foam {
namespace cloudCellFaces {
const polyMesh* boundMesh = nullptr;
const labelList* offsets = nullptr;
const labelList* indices = nullptr;
// Matches polyMeshTetDecomposition::triangleTetIndices, including the -1
// base-point fallback, without its mutable function-static warning counter.
static tetIndices faceTet(const polyMesh& mesh, label c, label f, label j)
{
    const face& polygon = mesh.faces()[f];
    const label stored = mesh.tetBasePtIs()[f];
    const label base = stored == -1 ? 0 : stored;
    const label a = (base + j) % polygon.size();
    const label b = polygon.fcIndex(a);
    const bool owner = mesh.faceOwner()[f] == c;
    return tetIndices(c, f, base, owner ? a : b, owner ? b : a, j);
}
List<tetIndices> tets(const polyMesh& mesh, label c)
{
    if (&mesh != boundMesh) return polyMeshTetDecomposition::cellTetIndices(mesh,c);
    const auto row = faces(mesh,c);
    label count = 0;
    forAll(row,i) count += mesh.faces()[row[i]].size()-2;
    List<tetIndices> result(count);
    label index = 0;
    forAll(row,i)
    {
        const label f = row[i];
        for (label j=1; j+1<mesh.faces()[f].size(); ++j)
            result[index++] = faceTet(mesh,c,f,j);
    }
    return result;
}
void findTet(const polyMesh& mesh, label c, const point& p, label& f, label& t)
{
    if (&mesh != boundMesh) { mesh.findTetFacePt(c,p,f,t); return; }
    const auto row = faces(mesh,c);
    forAll(row,i)
    {
        for (label j=1; j+1<mesh.faces()[row[i]].size(); ++j)
        {
            const auto tet = faceTet(mesh,c,row[i],j);
            if (tet.tet(mesh).inside(p)) { f=row[i]; t=j; return; }
        }
    }
    f=-1; t=-1;
}
bool inBounds(const polyMesh& mesh, const point& p, label c, scalar inflation)
{
    if (&mesh != boundMesh) return mesh.pointInCellBB(p,c,inflation);
    boundBox box(cell(faces(mesh,c).labels()).points(mesh.faces(),mesh.points()),false);
    if (inflation>SMALL) box.inflate(inflation);
    return box.contains(p);
}
void locate(const polyMesh& mesh, const point& p, label& c, label& f, label& t)
{
    if (&mesh != boundMesh)
    {
        c = mesh.findCell(p, polyMesh::CELL_TETS);
        f = t = -1;
        if (c >= 0) mesh.findTetFacePt(c, p, f, t);
        return;
    }

    label bestCell = mesh.nCells();
    label bestFace = -1, bestPt = -1;
    if (c >= 0 && c < bestCell)
    {
        const labelList& owner = mesh.faceOwner();
        const labelList& neighbour = mesh.faceNeighbour();
        DynamicList<label> queue;
        queue.append(c);
        label next = 0;
        for (label hop = 0; hop <= 2; ++hop)
        {
            const label levelEnd = queue.size();
            while (next < levelEnd)
            {
                const label candidate = queue[next++];
                findTet(mesh, candidate, p, f, t);
                if (f >= 0 && candidate < bestCell)
                {
                    bestCell = candidate;
                    bestFace = f;
                    bestPt = t;
                }
                if (hop == 2) continue;
                const auto row = faces(mesh, candidate);
                forAll(row, i)
                {
                    const label faceI = row[i];
                    if (faceI >= neighbour.size()) continue;
                    const label other = owner[faceI] == candidate
                        ? neighbour[faceI] : owner[faceI];
                    if (other >= 0 && findIndex(queue, other) < 0)
                        queue.append(other);
                }
            }
        }
    }

    // Edge and vertex neighbours can lie beyond two face hops. Check
    // lower labels before accepting the best local tetrahedron.
    for (label candidate = 0; candidate < bestCell; ++candidate)
    {
        findTet(mesh, candidate, p, f, t);
        if (f >= 0)
        {
            c = candidate;
            return;
        }
    }
    c = bestFace >= 0 ? bestCell : -1;
    f = bestFace;
    t = bestPt;
}
static const polyMesh* audited = nullptr;
static const char* stages[] = {"init","fill","step1","dlb","write","end"};
static int values[6];
static bool ever;
void startAudit(const polyMesh& mesh)
{
    audited = mesh.time().controlDict().lookupOrDefault<bool>("replicatedMesh",false) ? &mesh : nullptr;
    ever=false;
    for (int& v : values) v=-1;
    audit(mesh,"after mesh ctor");
}
void audit(const polyMesh& mesh, const char* stage)
{
    if (&mesh != audited) return;
    const int built=mesh.hasCells();
    for(int i=0;i<6;++i) if (!std::strcmp(stages[i],stage)) values[i]=built;
    std::fprintf(stderr,"sec32c_has_cells_stage: stage=%s built=%d first=%d pid=%ld\n",stage,built,built && !ever,long(::getpid()));
    ever |= built;
    if (!std::strcmp(stage,"end"))
        std::fprintf(stderr,"sec32c_has_cells_audit: init=%d fill=%d step1=%d dlb=%d write=%d end=%d ever_built=%d pid=%ld\n",
            values[0],values[1],values[2],values[3],values[4],values[5],int(ever),long(::getpid()));
}
}
}
