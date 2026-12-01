#pragma once

// A RapidJSON input stream over std::istream with a large buffer.
// rapidjson::IStreamWrapper (as shipped in older RapidJSON releases) asks the
// stream for every character, which limits parsing to a few tens of MB/s; an
// SDP written at thousands of bits is mostly digits. This wrapper reads the
// file in 1 MB pieces, so memory stays constant however large the block file.
// Every JSON block file is read through it.

#include <cstddef>
#include <istream>
#include <vector>

class Buffered_IStream_Wrapper
{
public:
  using Ch = char;

  explicit Buffered_IStream_Wrapper(std::istream &stream,
                                    const size_t buffer_size = 1 << 20)
      : stream(stream), buffer(buffer_size)
  {
    fill();
  }

  Ch Peek() const { return pos < end ? buffer[pos] : '\0'; }
  Ch Take()
  {
    if(pos >= end)
      return '\0';
    const Ch c = buffer[pos++];
    ++count;
    if(pos == end)
      fill();
    return c;
  }
  size_t Tell() const { return count; }

  // Not used for reading
  Ch *PutBegin() { return nullptr; }
  void Put(Ch) {}
  void Flush() {}
  size_t PutEnd(Ch *) { return 0; }

private:
  void fill()
  {
    pos = 0;
    end = 0;
    if(stream.good())
      {
        stream.read(buffer.data(), std::streamsize(buffer.size()));
        end = size_t(stream.gcount());
      }
  }

  std::istream &stream;
  std::vector<char> buffer;
  size_t pos = 0, end = 0, count = 0;
};
