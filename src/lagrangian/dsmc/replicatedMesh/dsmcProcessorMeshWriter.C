#include "dsmcProcessorMeshWriter.H"
#include "dsmcProcessorCloudWriter.H"
#include "faceIOList.H"
#include "dsmcCloud.H"
#include "cloudCellFaces.H"
#include "decompositionModel.H"
#include "fvFieldDecomposer.H"
#include "cyclicPolyPatch.H"
#include "processorCyclicPolyPatch.H"
#include "hexRef8Data.H"
#include "labelIOList.H"
#include "OSspecific.H"
#include <mpi.h>

#include <unordered_map>
#include <algorithm>
#include <fstream>
#include <cmath>
#include <cstdlib>
#include <vector>

namespace Foam
{
namespace dsmcProcessorMeshWriter
{
bool complete(const fileName& dir)
{
    for (const char* f : {"points","faces","owner","neighbour","boundary",
        "pointProcAddressing","faceProcAddressing","cellProcAddressing","boundaryProcAddressing"})
    {
        const fileName path(dir/f);
        if (isFile(path, false))
        {
            if (fileSize(path) <= 0) return false;
        }
        else if (!isFile(path + ".gz", false) || fileSize(path + ".gz") <= 0)
        {
            return false;
        }
    }
    return true;
}

bool allRanks(bool local)
{
    int value = local;
    MPI_Allreduce(MPI_IN_PLACE, &value, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    return value != 0;
}

void requireSameInstance(const word& chosen)
{
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    int len = chosen.size();
    MPI_Bcast(&len, 1, MPI_INT, 0, MPI_COMM_WORLD);
    std::string root(len, ' ');
    if (!rank) root = chosen;
    if (len) MPI_Bcast(&root[0], len, MPI_CHAR, 0, MPI_COMM_WORLD);
    if (!allRanks(len && root == static_cast<const std::string&>(chosen)))
        FatalErrorInFunction << "Missing or inconsistent processor mesh instance, local="
            << chosen << " root=" << root.c_str() << exit(FatalError);
}

word checkpointInstance(const Time& time, const fileName& proc)
{
    const instantList times = Time::findTimes(proc, time.constant());
    word chosen;
    forAllReverse(times, i)
    {
        if (times[i].name() != time.constant() && times[i].name() != time.timeName()
            && times[i].value() > time.value()) continue;
        const fileName dir(proc/times[i].name()/polyMesh::meshSubDir);
        if (!isDir(dir)) continue;
        if (complete(dir)) chosen = times[i].name();
        // The most recent existing directory must be complete on every rank.
        break;
    }
    requireSameInstance(chosen);
    return chosen;
}

word readCheckpoint(const Time& time, const fileName& proc, label& declaredCells)
{
    const fileName path(proc/time.timeName()/"uniform"/"dsmcProcessorMeshInstance");
    declaredCells = -1;
    const bool present = exists(path, true, false);
    if (allRanks(!present)) return checkpointInstance(time, proc);
    if (!allRanks(present))
        FatalErrorInFunction << "Missing mesh instance declaration on some ranks at "
            << path << exit(FatalError);

    if (!allRanks(isFile(path, false)))
        FatalErrorInFunction << "Invalid processor declaration file at " << path << exit(FatalError);
    std::ifstream in(path.c_str());
    std::string key, instance, countKey, extra;
    const bool parsed = (in >> key >> instance >> countKey >> declaredCells)
        && key == "meshInstance" && countKey == "nCells" && declaredCells > 0
        && !(in >> extra) && in.eof() && !in.bad();
    char* end = nullptr;
    const double t = std::strtod(instance.c_str(), &end);
    const bool validTime = instance == time.constant()
        || (end != instance.c_str() && !*end && std::isfinite(t)
            && (instance == time.timeName() || t <= time.value())
            && instance.find_first_not_of("0123456789.+-eE") == std::string::npos);
    if (!allRanks(parsed && validTime))
        FatalErrorInFunction << "Invalid mesh instance declaration at " << path << exit(FatalError);

    const word chosen(instance);
    requireSameInstance(chosen);
    if (!allRanks(complete(proc/chosen/polyMesh::meshSubDir)))
        FatalErrorInFunction << "Incomplete declared processor checkpoint mesh "
            << proc/chosen/polyMesh::meshSubDir << exit(FatalError);
    return chosen;
}

void writeCheckpoint(const fileName& timeDir, const word& instance, label cells)
{
    const fileName dir(timeDir/"uniform");
    const fileName path(dir/"dsmcProcessorMeshInstance");
    if (!mkDir(dir)) FatalErrorInFunction << "Cannot create " << dir << exit(FatalError);
    std::ofstream out(path.c_str());
    out << "meshInstance " << instance.c_str() << "\nnCells " << cells << '\n';
    out.flush();
    out.close();
    if (!allRanks(!out.fail()))
        FatalErrorInFunction << "Failed writing or closing processor declaration at " << path
            << exit(FatalError);
}

namespace
{
struct Segment
{
    label patch;
    DynamicList<label> faces;
    explicit Segment(label id) : patch(id) {}
};

void appendInterface(std::vector<Segment>& segments, label id, label face)
{
    if (segments.empty() || segments.back().patch != id) segments.emplace_back(id);
    segments.back().faces.append(face);
}

// Match CompactIOList's ASCII class and binary overflow fallback, and the
// uncompressed boundary file selected by polyBoundaryMesh::writeObject.
void writeMeshObject(const regIOobject& object)
{
    auto format = object.time().writeFormat();
    auto compression = object.time().writeCompression();
    word headerClass(object.type());
    if (const auto* faces = dynamic_cast<const faceCompactIOList*>(&object))
    {
        if (format == IOstream::BINARY)
        {
            int64_t elements = 0;
            for (const face& f : *faces) elements += f.size();
            if (elements > labelMax) format = IOstream::ASCII;
        }
        if (format == IOstream::ASCII) headerClass = faceIOList::typeName;
    }
    else if (isA<polyBoundaryMesh>(object))
        compression = IOstream::UNCOMPRESSED;

    if (!processorCloudIO::writeObjectChecked(object, format, compression, headerClass))
        FatalErrorInFunction << "Failed writing " << object.objectPath() << exit(FatalError);
}

void writeAddress(const polyMesh& mesh, const char* name, const labelUList& values)
{
    labelIOList data(IOobject(name,mesh.facesInstance(),mesh.meshSubDir,mesh,
        IOobject::NO_READ,IOobject::NO_WRITE), labelList(values));
    writeMeshObject(data);
}

typedef std::unordered_map<label,label> Address;

// One bit per global id. The prefix gives its ascending local rank.
class BitmapRank
{
    struct Block { std::uint64_t bits; label prefix; };
    std::vector<Block> blocks_;
    label limit_;
public:
    explicit BitmapRank(label n) : blocks_((std::size_t(n)+63)/64), limit_(n) {}
    void mark(label i)
    {
        if (i < 0 || i >= limit_) FatalErrorInFunction << "Bad topology id " << i << exit(FatalError);
        blocks_[unsigned(i)/64].bits |= std::uint64_t(1) << (unsigned(i)%64);
    }
    label finish()
    {
        label count = 0;
        for (auto& b : blocks_) { b.prefix = count; count += __builtin_popcountll(b.bits); }
        return count;
    }
    label index(label i) const
    {
        if (i < 0 || i >= limit_) return -1;
        const auto& b = blocks_[unsigned(i)/64];
        const auto bit = std::uint64_t(1) << (unsigned(i)%64);
        return b.bits & bit ? b.prefix + __builtin_popcountll(b.bits & (bit-1)) : -1;
    }
    void addresses(labelList& dest) const
    {
        for (std::size_t w=0; w<blocks_.size(); ++w)
        {
            label pos = blocks_[w].prefix;
            for (auto bits=blocks_[w].bits; bits; bits &= bits-1)
                dest[pos++] = label(64*w + __builtin_ctzll(bits));
        }
    }
};

label hashIndex(const Address& map, label id)
{
    const auto it = map.find(id);
    return it == map.end() ? -1 : it->second;
}

label required(label local, label global)
{
    if (local < 0) FatalErrorInFunction << "Missing processor topology id " << global << exit(FatalError);
    return local;
}

template<class Zone, class Lookup>
std::vector<std::pair<label,label>> members(const Zone& zone, const Lookup& address)
{
    std::vector<std::pair<label,label>> entries;
    forAll(zone, i)
    {
        const label local = address(zone[i]);
        if (local >= 0) entries.emplace_back(local,i);
    }
    std::sort(entries.begin(),entries.end());
    return entries;
}

autoPtr<cellZone> cloneZone(const cellZone& zone, cellZoneMesh& mesh, label z, const labelList& local)
{
    return zone.clone(local,z,mesh);
}
autoPtr<pointZone> cloneZone(const pointZone& zone, pointZoneMesh& mesh, label z, const labelList& local)
{
    return zone.clone(mesh,z,local);
}

template<class Zones, class Lookup>
void copyZones(const Zones& old, Zones& result, const Lookup& address)
{
    result.clearAddressing();
    result.setSize(old.size());
    forAll(old,z)
    {
        const auto entries = members(old[z], address);
        labelList local(entries.size());
        forAll(local,i) local[i] = entries[i].first;
        result.set(z,cloneZone(old[z],result,z,local));
    }
    if (old.size()) result.writeOpt() = IOobject::AUTO_WRITE;
}
}

void write(const fvMesh& mesh, const labelList& owners, const labelList& cells,
    label rank, label ranks, const word& instance, dsmcCloud& cloud, bool profile)
{
    if (readLabel(decompositionModel::New(mesh).lookup("numberOfSubdomains")) != ranks
        || owners.size() != mesh.nCells())
        FatalErrorInFunction << "Inconsistent replicated decomposition" << exit(FatalError);
    label owned = 0;
    forAll(owners,c)
    {
        if (owners[c] < 0 || owners[c] >= ranks)
            FatalErrorInFunction << "Invalid owner for cell " << c << exit(FatalError);
        if (owners[c] == rank && (owned >= cells.size() || cells[owned++] != c))
            FatalErrorInFunction << "Owned cell list disagrees at " << c << exit(FatalError);
    }
    if (owned != cells.size()) FatalErrorInFunction << "Invalid owned cell count" << exit(FatalError);

    const auto& own = mesh.faceOwner();
    const auto& nei = mesh.faceNeighbour();
    const auto& patches = mesh.boundaryMesh();
    DynamicList<label> faceAddr;
    std::vector<std::vector<Segment>> interfaces(ranks);
    forAll(nei,f)
    {
        const label a = owners[own[f]], b = owners[nei[f]];
        if (a == rank && b == rank) faceAddr.append(f+1);
        else if (a == rank) appendInterface(interfaces[b],-1,f+1);
        else if (b == rank) appendInterface(interfaces[a],-1,-(f+1));
    }

    labelList starts(patches.size()), sizes(patches.size());
    forAll(patches,p)
    {
        const auto& patch = patches[p];
        const auto* cyc = dynamic_cast<const cyclicPolyPatch*>(&patch);
        starts[p] = faceAddr.size();
        forAll(patch,i)
        {
            const label f = patch.start()+i;
            if (owners[own[f]] == rank &&
                (!cyc || owners[own[cyc->neighbPatch().start()+i]] == rank))
                faceAddr.append(f+1);
        }
        sizes[p] = faceAddr.size()-starts[p];
    }
    for (int pass=0; pass<4; ++pass)
    {
        forAll(patches,p)
        {
            const auto* cyc = dynamic_cast<const cyclicPolyPatch*>(&patches[p]);
            if (!cyc || cyc->owner() != (pass == 0 || pass == 3)) continue;
            forAll(*cyc,i)
            {
                const label f = cyc->start()+i;
                if (owners[own[f]] != rank) continue;
                const label other = owners[own[cyc->neighbPatch().start()+i]];
                if (pass < 2 ? rank < other : rank > other)
                    appendInterface(interfaces[other],p,f+1);
            }
        }
    }
    label patchCount = patches.size();
    const label interfaceStart = faceAddr.size();
    for (label other=0; other<ranks; ++other)
    {
        if (other == rank) continue;
        auto& segments = interfaces[other];
        if (segments.empty()) segments.emplace_back(-1);
        patchCount += segments.size();
        for (const auto& s : segments) faceAddr.append(s.faces);
    }

    const auto& globalFaces = mesh.faces();
    Address pointMap, faceMap, cellMap;
    const bool compact = mesh.time().controlDict().lookupOrDefault<bool>
        ("replicatedMeshProcessorCompactMeshMaps", false);
    BitmapRank pointRank(compact ? mesh.nPoints() : 0), faceRank(compact ? mesh.nFaces() : 0);
    labelList pointAddr;
    std::vector<std::int32_t> facePermutation;
    const auto& ownedIndex = cloud.ownedCellIndex();
    bool borrowCells = compact && ownedIndex.valid() && ownedIndex.nCells() == mesh.nCells()
        && ownedIndex.nOwned() == cells.size();
    if (compact)
    {
        for (label i=0; borrowCells && i<cells.size(); ++i)
            borrowCells = ownedIndex.index(cells[i]) == i;
        for (label addr : faceAddr)
        {
            const label f = mag(addr)-1;
            faceRank.mark(f);
            for (label v : globalFaces[f]) pointRank.mark(v);
        }
        pointAddr.setSize(pointRank.finish());
        pointRank.addresses(pointAddr);
        if (faceRank.finish() != faceAddr.size())
            FatalErrorInFunction << "Duplicate processor face address" << exit(FatalError);
        static_assert(sizeof(label) == sizeof(std::int32_t), "Int32 processor addressing required");
        facePermutation.resize(faceAddr.size());
        forAll(faceAddr,i) facePermutation[faceRank.index(mag(faceAddr[i])-1)] = i;
        Info<< "sec34_p3_4c1: rank=" << rank << " cells=" << (borrowCells ? "owned" : "binary")
            << " points=" << pointAddr.size() << " faces=" << faceAddr.size() << endl;
    }
    else
    {
        faceMap.reserve(faceAddr.size());
        cellMap.reserve(cells.size());
        forAll(cells,i) cellMap.emplace(cells[i],i);
        forAll(faceAddr,i)
        {
            const label f = mag(faceAddr[i])-1;
            faceMap.emplace(f,i);
            for (label v : globalFaces[f]) pointMap.emplace(v,0);
        }
        pointAddr.setSize(pointMap.size());
        label next = 0;
        for (const auto& kv : pointMap) pointAddr[next++] = kv.first;
        Foam::sort(pointAddr);
        forAll(pointAddr,i) pointMap.at(pointAddr[i]) = i;
    }
    const auto pointLocal = [&](label v) { return compact ? pointRank.index(v) : hashIndex(pointMap,v); };
    const auto faceLocal = [&](label f) -> label
    {
        if (!compact) return hashIndex(faceMap,f);
        const label i = faceRank.index(f);
        return i < 0 ? -1 : facePermutation[i];
    };
    const auto cellLocal = [&](label c) -> label
    {
        if (!compact) return hashIndex(cellMap,c);
        if (borrowCells) return ownedIndex.index(c);
        if (cells.empty()) return -1;
        const auto it = std::lower_bound(cells.begin(), cells.end(), c);
        return it != cells.end() && *it == c ? label(it-cells.begin()) : -1;
    };
    pointField points(pointAddr.size());
    forAll(points,i) points[i] = mesh.points()[pointAddr[i]];
    faceList faces(faceAddr.size());
    forAll(faces,i)
    {
        const face& original = globalFaces[mag(faceAddr[i])-1];
        faces[i] = faceAddr[i] > 0 ? original : original.reverseFace();
        for (auto& v : faces[i]) v = required(pointLocal(v),v);
    }
    cellList procCells(cells.size());
    if (cloudCellFaces::boundMesh == &mesh)
    {
        forAll(cells,i)
        {
            auto row = cloudCellFaces::faces(mesh,cells[i]);
            procCells[i].setSize(row.size());
            forAll(row,j) procCells[i][j] = required(faceLocal(row[j]),row[j]);
        }
    }
    else
    {
        // primitiveMesh::calcCells fills owner faces first, then neighbours.
        List<DynamicList<label>> rows(cells.size());
        forAll(own,f) if (owners[own[f]] == rank) rows[required(cellLocal(own[f]),own[f])].append(required(faceLocal(f),f));
        forAll(nei,f) if (owners[nei[f]] == rank) rows[required(cellLocal(nei[f]),nei[f])].append(required(faceLocal(f),f));
        forAll(rows,i) procCells[i].transfer(rows[i]);
    }
    const auto& time = mesh.time();
    fileName path(time.caseName()/fileName("processor"+Foam::name(rank)));
    mkDir(time.rootPath()/path);
    Time db(Time::controlDictName,time.rootPath(),path,word("system"),word("constant"));
    db.setTime(time);
    polyMesh proc(IOobject(mesh.polyMesh::name(),instance,db),
        xferMove(points),xferMove(faces),xferMove(procCells),true);

    List<polyPatch*> boundary(patchCount,nullptr);
    forAll(patches,p)
    {
        fvFieldDecomposer::patchFieldDecomposer mapper(
            SubList<label>(faceAddr,sizes[p],starts[p]),patches[p].start());
        boundary[p] = patches[p].clone(proc.boundaryMesh(),p,mapper.directAddressing(),starts[p]).ptr();
    }
    label index = patches.size(), start = interfaceStart;
    for (label other=0; other<ranks; ++other)
    {
        for (const auto& s : interfaces[other])
        {
            label n = s.faces.size();
            if (s.patch == -1)
                boundary[index] = new processorPolyPatch(n,start,index,proc.boundaryMesh(),rank,other);
            else
            {
                const auto& orig = refCast<const cyclicPolyPatch>(patches[s.patch]);
                boundary[index] = new processorCyclicPolyPatch(n,start,index,proc.boundaryMesh(),
                    rank,other,orig.name(),orig.transform());
            }
            start += n;
            ++index;
        }
    }
    proc.addPatches(boundary,true);
    copyZones(mesh.pointZones(),proc.pointZones(),pointLocal);
    copyZones(mesh.cellZones(),proc.cellZones(),cellLocal);
    const auto& fz = mesh.faceZones();
    auto& localZones = proc.faceZones();
    localZones.clearAddressing();
    localZones.setSize(fz.size());
    forAll(fz,z)
    {
        const auto entries = members(fz[z],faceLocal);
        labelList local(entries.size());
        boolList flips(entries.size());
        forAll(local,i)
        {
            local[i] = entries[i].first;
            flips[i] = fz[z].flipMap()[entries[i].second] != (faceAddr[local[i]] < 0);
        }
        localZones.set(z,fz[z].clone(local,flips,z,localZones));
    }
    if (fz.size()) localZones.writeOpt() = IOobject::AUTO_WRITE;
    IOstream::defaultPrecision(max(10u,IOstream::defaultPrecision()));
    forAllConstIter(objectRegistry, proc, iter)
    {
        if (iter()->writeOpt() != IOobject::NO_WRITE) writeMeshObject(*iter());
    }
    hexRef8Data base(IOobject("dummy",mesh.facesInstance(),mesh.meshSubDir,mesh,
        IOobject::READ_IF_PRESENT,IOobject::NO_WRITE,false));
    {
        // Register the subset's optional objects so each native payload can
        // use the same checked stream without copying refinement data.
        hexRef8Data subset(IOobject("dummy",instance,proc.meshSubDir,proc,
            IOobject::NO_READ,IOobject::NO_WRITE,true),base,cells,pointAddr);
        for (const char* name : {"cellLevel","pointLevel","level0Edge","refinementHistory"})
        {
            const auto entry = proc.find(name);
            if (entry != proc.end()) writeMeshObject(*entry());
        }
    }
    writeAddress(proc,"pointProcAddressing",pointAddr);
    writeAddress(proc,"faceProcAddressing",faceAddr);
    writeAddress(proc,"cellProcAddressing",cells);
    labelList boundaryAddr(identity(patches.size()));
    boundaryAddr.setSize(patchCount,-1);
    writeAddress(proc,"boundaryProcAddressing",boundaryAddr);
    if (profile) cloud.processorWriteProfile("local_mesh_live",cells.size(),
        faceAddr.size(),proc.nInternalFaces(),pointAddr.size());
    Info<< "sec33_local_mesh: enabled=1 cells=" << cells.size() << " faces="
        << faceAddr.size() << " points=" << pointAddr.size() << " rank=" << rank
        << " instance=" << instance << endl;
}
}
}
