#ifndef dsmcProcessorCloudWriter_H
#define dsmcProcessorCloudWriter_H

#include "OFstream.H"
#include "gzstream.h"
#include "regIOobject.H"
#include "OSspecific.H"
#include <array>
#include "labelList.H"
#include "dsmcOwnedCellIndex.H"

namespace Foam
{
class dsmcCloud;
class dsmcParcel;
class passiveParticleCloud;

namespace processorCloudIO
{
inline void closeFile(OFstream& os)
{
    os.flush();
    std::ostream& stream = os.stdStream();
    const bool flushed = os.good() && stream.good();
    bool closed = false;
    if (auto* gzip = dynamic_cast<ogzstream*>(&stream))
    {
        closed = gzip->rdbuf()->close() != nullptr;
    }
    else if (auto* plain = dynamic_cast<std::ofstream*>(&stream))
    {
        plain->close();
        closed = !plain->fail();
    }
    if (!flushed || !closed || stream.fail())
        FatalErrorInFunction << "Output flush or close failed for " << os.name()
            << " (flush=" << flushed << ", close=" << closed << ')' << exit(FatalError);
}

// Processor-local objects have an explicit output instance and no file watches.
// Use their native header, virtual payload and divider on the same OFstream.
inline bool writeObjectChecked
(
    const regIOobject& object,
    IOstream::streamFormat format,
    IOstream::compressionType compression,
    const word& headerClass
)
{
    if (!mkDir(object.path())) return false;
    OFstream os(object.objectPath(), format, IOstream::currentVersion, compression);
    if (!os.good() || !object.writeHeader(os, headerClass)) return false;
    const bool written = object.writeData(os);
    object.writeEndDivider(os);
    closeFile(os);
    return written;
}

// Emit the binary UList envelope once. All chunks share the OFstream's
// underlying streambuf, including when it is a gzstreambuf.
template<class T, class Range, class Value>
void writeBinaryList(OFstream& os,label n,const Range& items,const Value& value)
{
    os << nl << n << nl;
    if (!n) return;
    os << token::BEGIN_LIST;
    std::array<T, 65536/sizeof(T)> chunk;
    size_t used = 0;
    for (const auto& item : items)
    {
        chunk[used++] = value(item);
        if (used == chunk.size())
        {
            os.stdStream().write(reinterpret_cast<const char*>(chunk.data()), used*sizeof(T));
            used = 0;
        }
    }
    if (used) os.stdStream().write(reinterpret_cast<const char*>(chunk.data()), used*sizeof(T));
    os << token::END_LIST;
}
}

class ProcessorParcelCells
{
    const dsmcOwnedCellIndex* owned_;
    const labelList& dense_;
public:
    ProcessorParcelCells(const dsmcOwnedCellIndex* owned, const labelList& dense)
    : owned_(owned), dense_(dense) {}
    label operator[](label cell) const
    {
        if (owned_) return owned_->index(cell);
        return cell >= 0 && cell < dense_.size() ? dense_[cell] : -1;
    }
};

class dsmcProcessorCloudWriter
{
    // One bit for each contiguous field, in descriptor order.
    unsigned uniform_;
    const dsmcParcel* first_;

public:
    dsmcProcessorCloudWriter() : uniform_(~0u), first_(nullptr) {}
    void observe(const dsmcParcel&);
    void write
    (
        const dsmcCloud&, const passiveParticleCloud&, const ProcessorParcelCells&,
        label count, const int flags[5], IOstream::streamFormat,
        IOstream::compressionType
    ) const;
};
}
#endif
