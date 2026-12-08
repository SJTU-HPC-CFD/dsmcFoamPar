#include "dsmcProcessorCloudWriter.H"
#include "dsmcCloud.H"
#include "passiveParticleCloud.H"
#include "IOField.H"
#include "OFstream.H"
#include "OSspecific.H"
#include <array>

namespace Foam
{
namespace
{
typedef dsmcParcel P;

template<class T> struct Column
{
    const char* name;
    int flag;
    T (*value)(const P&);
};

const Column<label> labels[] =
{
    {"origProcId",-1, [](const P& p){return p.origProc();}},
    {"origId",-1, [](const P& p){return p.origId();}},
    {"typeId",-1, [](const P& p){return p.typeId();}},
    {"newParcel",-1, [](const P& p){return p.newParcel();}},
    {"classification",-1, [](const P& p){return p.classification();}},
    {"ELevel",2, [](const P& p){return p.ELevel();}},
    {"stuckToWall",3, [](const P& p){return label(p.isStuck());}},
    {"isTracked",4, [](const P& p){return label(p.isTracked());}},
    {"inPatchId",4, [](const P& p){return p.isTracked() ? p.tracked().inPatchId() : -1;}}
};
const Column<scalar> scalars[] =
{
    {"radialWeight",0, [](const P& p){return p.RWF();}},
    {"ERot",1, [](const P& p){return p.ERot();}},
    {"tracerInitialTime",4, [](const P& p){return p.isTracked() ? p.tracked().initialTime() : scalar(0);}}
};
const Column<vector> vectors[] =
{
    {"U",-1, [](const P& p){return p.U();}},
    {"tracerInitialPosition",4, [](const P& p){return p.isTracked() ? p.tracked().initialPosition() : vector::zero;}},
    {"tracerCurrentPosition",4, [](const P& p){return p.isTracked() ? p.tracked().currentPosition() : vector::zero;}},
    {"tracerDistanceTravelled",4, [](const P& p){return p.isTracked() ? p.tracked().distanceTravelledVector() : vector::zero;}}
};

template<class T, size_t N>
void compare(const Column<T> (&cols)[N], const P& p, const P& first,
             unsigned& uniform, unsigned& bit)
{
    for (const auto& col : cols)
    {
        if ((uniform & bit) && col.value(p) != col.value(first)) uniform &= ~bit;
        bit <<= 1;
    }
}

template<class Body>
void writeFile(const IOobject& io, const word& type, IOstream::streamFormat fmt,
               IOstream::compressionType cmp, const Body& body)
{
    if (!mkDir(io.path()))
        FatalErrorInFunction << "Cannot create " << io.path() << exit(FatalError);
    OFstream os(io.objectPath(), fmt, IOstream::currentVersion, cmp);
    if (!io.writeHeader(os, type))
        FatalErrorInFunction << "Cannot write " << io.objectPath() << exit(FatalError);
    body(os);
    io.writeEndDivider(os);
    processorCloudIO::closeFile(os);
}

template<class T, size_t N>
void writeColumns(const Column<T> (&cols)[N], const dsmcCloud& cloud,
    const passiveParticleCloud& registry, label n, const int flags[5],
    unsigned uniform, unsigned& bit, IOstream::streamFormat fmt, IOstream::compressionType cmp)
{
    for (const auto& col : cols)
    {
        const bool equal = uniform & bit;
        bit <<= 1;
        if (col.flag >= 0 && !flags[col.flag]) continue;
        writeFile(registry.fieldIOobject(col.name, IOobject::NO_READ),
            IOField<T>::typeName, fmt, cmp, [&](OFstream& os)
        {
            if (fmt == IOstream::BINARY)
            {
                processorCloudIO::writeBinaryList<T>(os,n,cloud,col.value);
            }
            else if (n > 1 && equal)
            {
                os << n << token::BEGIN_BLOCK << col.value(*cloud.first()) << token::END_BLOCK;
            }
            else if (n <= 10)
            {
                os << n << token::BEGIN_LIST;
                label i = 0;
                forAllConstIter(Cloud<P>, cloud, it)
                {
                    if (i++) os << token::SPACE;
                    os << col.value(it());
                }
                os << token::END_LIST;
            }
            else
            {
                os << nl << n << nl << token::BEGIN_LIST << nl;
                forAllConstIter(Cloud<P>, cloud, it) os << col.value(it()) << nl;
                os << token::END_LIST << nl;
            }
        });
    }
}

template<class T, class Row>
void writeRows(const char* name, const Row& row, const dsmcCloud& cloud,
    const passiveParticleCloud& registry, label n, IOstream::streamFormat fmt,
    IOstream::compressionType cmp)
{
    writeFile(registry.fieldIOobject(name, IOobject::NO_READ),
        IOField<Field<T>>::typeName, fmt, cmp, [&](OFstream& os)
    {
        if (n <= 1)
        {
            os << n << token::BEGIN_LIST;
            if (n) os << row(*cloud.first());
            os << token::END_LIST;
        }
        else
        {
            os << nl << n << nl << token::BEGIN_LIST << nl;
            forAllConstIter(Cloud<P>, cloud, it) os << row(it()) << nl;
            os << token::END_LIST << nl;
        }
    });
}
}

void dsmcProcessorCloudWriter::observe(const P& p)
{
    if (!first_) first_ = &p;
    unsigned bit = 1;
    compare(labels, p, *first_, uniform_, bit);
    compare(scalars, p, *first_, uniform_, bit);
    compare(vectors, p, *first_, uniform_, bit);
}

void dsmcProcessorCloudWriter::write
(
    const dsmcCloud& cloud, const passiveParticleCloud& registry, const ProcessorParcelCells& local,
    label n, const int flags[5], IOstream::streamFormat fmt, IOstream::compressionType cmp
) const
{
    if (n)
    {
        writeFile(registry.fieldIOobject("positions", IOobject::NO_READ),
            Cloud<passiveParticle>::typeName, fmt, cmp, [&](OFstream& os)
        {
            os << n << nl << token::BEGIN_LIST << nl;
            forAllConstIter(Cloud<P>, cloud, it)
            {
                const P& p = it();
                passiveParticle output(registry.pMesh(), p.position(), local[p.cell()], true);
                output.write(os, false);
                os << nl;
            }
            os << token::END_LIST << endl;
        });
    }

    if (cloud.time().controlDict().lookupOrDefault<bool>("replicatedMeshProcessorWriteProfile",false))
        cloud.processorWriteProfile("stream_positions_finished");
    unsigned bit = 1;
    writeColumns(labels, cloud, registry, n, flags, uniform_, bit, fmt, cmp);
    writeColumns(scalars, cloud, registry, n, flags, uniform_, bit, fmt, cmp);
    writeColumns(vectors, cloud, registry, n, flags, uniform_, bit, fmt, cmp);
    writeRows<label>("vibLevel", [](const P& p){return p.decodedVibLevels();}, cloud, registry, n, fmt, cmp);
    if (flags[3])
    {
        const scalarField zeros(4, scalar(0));
        const vectorField zeroVectors(4, vector::zero);
        writeRows<scalar>("wallTemperature", [&](const P& p) -> const scalarField&
        { return p.isStuck() ? p.stuck().wallTemperature() : zeros; }, cloud, registry, n, fmt, cmp);
        writeRows<vector>("wallVectors", [&](const P& p) -> const vectorField&
        { return p.isStuck() ? p.stuck().wallVectors() : zeroVectors; }, cloud, registry, n, fmt, cmp);
    }
}
}
