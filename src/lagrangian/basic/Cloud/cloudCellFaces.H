#ifndef cloudCellFaces_H
#define cloudCellFaces_H
#include "polyMesh.H"
#include "tetIndices.H"
namespace Foam {
namespace cloudCellFaces {
extern const polyMesh* boundMesh;
extern const labelList* offsets;
extern const labelList* indices;
class FaceRow
{
    const labelUList row_;
public:
    explicit FaceRow(const labelUList& row) : row_(row) {}
    FaceRow(const label* p, label n) : row_(const_cast<label*>(p),n) {}
    label size() const { return row_.size(); }
    label operator[](label i) const { return row_[i]; }
    const labelUList& labels() const { return row_; }
};
inline FaceRow faces(const polyMesh& mesh, label c)
{
    if (&mesh != boundMesh) return FaceRow(mesh.cells()[c]);
    const label start = (*offsets)[c];
    return FaceRow(indices->cdata()+start, (*offsets)[c+1]-start);
}
List<tetIndices> tets(const polyMesh&, label);
void findTet(const polyMesh&, label, const point&, label&, label&);
bool inBounds(const polyMesh&, const point&, label, scalar);
void locate(const polyMesh&, const point&, label&, label&, label&);
inline label findCell(const polyMesh& mesh, const point& p)
{
    if (&mesh != boundMesh) return mesh.findCell(p);
    label c = -1, f, t;
    locate(mesh, p, c, f, t);
    return c;
}
void startAudit(const polyMesh&);
void audit(const polyMesh&, const char*);
}
}
#endif
