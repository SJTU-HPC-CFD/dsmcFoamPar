#ifndef cloudTetObservation_H
#define cloudTetObservation_H
#include "labelList.H"
namespace Foam
{
class polyMesh;
using TetObserver = void (*)(const polyMesh&, const labelList&);
inline TetObserver& cloudTetObserver()
{
    static TetObserver callback = nullptr;
    return callback;
}
inline void observeCloudTet(const polyMesh& mesh, const labelList& tet)
{
    if (cloudTetObserver()) cloudTetObserver()(mesh, tet);
}
}
#endif
