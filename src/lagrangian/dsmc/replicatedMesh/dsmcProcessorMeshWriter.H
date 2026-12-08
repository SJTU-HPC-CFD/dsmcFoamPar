#ifndef dsmcProcessorMeshWriter_H
#define dsmcProcessorMeshWriter_H
#include "fvMesh.H"

namespace Foam
{
class dsmcCloud;
namespace dsmcProcessorMeshWriter
{
bool allRanks(bool local);
void requireSameInstance(const word& instance);
word readCheckpoint(const Time&, const fileName& processorDir, label& declaredCells);
void writeCheckpoint(const fileName& timeDir, const word& instance, label cells);
bool complete(const fileName& polyMeshDirectory);
word checkpointInstance(const Time&, const fileName& processorDir);
void write(const fvMesh&, const labelList& owners, const labelList& cells,
    label rank, label ranks, const word& instance, dsmcCloud&, bool profile);
}
}
#endif
