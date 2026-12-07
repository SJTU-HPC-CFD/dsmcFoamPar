/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2026 hyStrath
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of hyStrath, a derivative work of OpenFOAM.
    hyStrath is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.
    hyStrath is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

Namespace
    Foam::dsmcMeshPageShare

Description
    memory_opt.md section 22 (mem22s): let the MPI ranks of one node share
    ONE physical copy of the large read-only mesh arrays (points, faceOwner,
    faceNeighbour, cellCentres, faceCentres, faceAreas, cellVolumes).

    Switched on by the controlDict key replicatedMeshShareMeshPages
    (default false).  Everything is collective over MPI_COMM_WORLD and is
    called once, at the end of dsmcReplicatedMesh::initialize().

    Per array (the sequence is identical on every rank of a node):
      1. the local page-aligned interior [alignUp(begin), alignDown(end)) is
         determined; the array is eligible only when it is a stand-alone glibc
         mmap chunk (chunk header IS_MMAPPED bit set, data offset 16 inside
         the page, /proc/self/maps VMA anonymous rw-p covering the chunk) so
         that the chunk header page and the tail page are never replaced;
      2. node rank 0 (publisher) creates a uniquely named POSIX shm object
         (/dsmcMeshShare.<jobid>.<publisher pid>.<n>.<array>) and fills it
         (fill mode "publisher": the publisher writes everything; "split": the
         object is only ftruncate'd and every node rank writes its own slice,
         so the pages are first-touched on different NUMA domains);
      3. every node rank opens the object; when ALL of them hold a descriptor
         the publisher shm_unlink's the name (the object lives on through the
         open descriptors and the mappings, so nothing can be left behind in
         /dev/shm if a process dies afterwards);
      4. every rank memcmp's its own region against the shared content; the
         array is replaced only if ALL node ranks found it identical (no Fatal
         on a mismatch: the array is skipped and a warning is printed);
      5. every rank mmap()s the object over its own region with
         PROT_READ, MAP_SHARED | MAP_FIXED (| MAP_POPULATE), which releases
         the private anonymous pages.

    The arrays are read only after initialize(); a write would raise SIGSEGV
    (intended).  Meshes other than staticFvMesh are never touched.

\*---------------------------------------------------------------------------*/

#ifndef dsmcMeshPageShare_H
#define dsmcMeshPageShare_H

#include "dictionary.H"

namespace Foam
{

class fvMesh;

namespace dsmcMeshPageShare
{

//- Collective over MPI_COMM_WORLD (all ranks must call it).  Reads
//  replicatedMeshShareMeshPages (bool, false), replicatedMeshShareMeshPagesFill
//  ("publisher" | "split", publisher) from controlDict.  No-op, without any
//  collective call, when the switch is off.
void shareCsr(const fvMesh&, const dictionary&);
void shareObservedTet(const fvMesh& mesh, const dictionary& controlDict);
void run(const fvMesh& mesh, const dictionary& controlDict);

} // End namespace dsmcMeshPageShare

} // End namespace Foam

#endif
