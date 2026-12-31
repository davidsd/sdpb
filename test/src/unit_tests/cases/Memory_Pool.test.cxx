#include "sdpb/matrix/kernels/Memory_Pool.hxx"

#include <catch2/catch_amalgamated.hpp>

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

using Sdpb::kernels::Memory_Pool;

namespace
{
size_t num_mappings()
{
  std::ifstream maps("/proc/self/maps");
  size_t result = 0;
  for(std::string line; std::getline(maps, line);)
    ++result;
  return result;
}
}

TEST_CASE("Memory_Pool")
{
  // Never destroyed, like the program's pool: its areas stay
  auto &pool = *std::make_unique<Memory_Pool>().release();
  const auto get = [&](const size_t bytes) {
    return static_cast<char *>(pool.get(bytes, Memory_Pool::class_of(bytes)));
  };

  SECTION("pieces don't overlap")
  {
    const std::vector<size_t> sizes = {
      5000,    size_t(3) << 20, 160000, size_t(40) << 20,
      2100000, size_t(1) << 28,
    };
    std::vector<std::pair<char *, size_t>> pieces;
    for(int round = 0; round < 8; ++round)
      for(const size_t bytes : sizes)
        {
          char *const piece = get(bytes);
          const size_t alignment = bytes >= size_t(1) << 21 ? 1 << 21 : 4096;
          REQUIRE(reinterpret_cast<uintptr_t>(piece) % alignment == 0);
          piece[0] = piece[bytes - 1] = char(pieces.size());
          pieces.emplace_back(piece, bytes);
        }
    std::sort(pieces.begin(), pieces.end());
    for(size_t i = 1; i < pieces.size(); ++i)
      REQUIRE(pieces[i - 1].first + pieces[i - 1].second <= pieces[i].first);
  }

  SECTION("pages of free pieces go back above the limit")
  {
    const size_t bytes = size_t(4) << 20;
    pool.hold_at_most(2 * bytes);
    std::vector<char *> pieces;
    for(int i = 0; i < 2; ++i)
      {
        pieces.push_back(get(bytes));
        std::memset(pieces.back(), 1, bytes);
      }
    CHECK(pool.room() == 0);
    for(char *piece : pieces)
      pool.give_back(piece, Memory_Pool::class_of(bytes));
    CHECK(pool.room() == 2 * bytes);
    // The larger free pieces make room for this one
    char *const other = get(bytes / 2);
    other[0] = 1;
    CHECK(pool.room() == 2 * bytes - bytes / 2);
    for(int i = 0; i < 2; ++i)
      {
        char *const piece = get(bytes);
        CHECK(std::count(pieces.begin(), pieces.end(), piece) == 1);
        piece[bytes - 1] = 2;
      }
  }

#ifdef __linux__
  SECTION("release between stages keeps live matrices and the limit")
  {
    const size_t bytes = GENERATE(size_t(8192), size_t(4) << 20);
    pool.hold_at_most(3 * bytes);
    char *const live = get(bytes);
    char *const released = get(bytes);
    live[0] = released[0] = 1;
    pool.give_back(released, Memory_Pool::class_of(bytes));
    pool.release_unused();
    CHECK(pool.room() == 2 * bytes);
    CHECK(live[0] == 1);
    char *const reused = get(bytes);
    REQUIRE(reused == released);
    CHECK(reused[0] == 0); // Linux MADV_DONTNEED
  }

  SECTION("free lists smaller than a large page also count against the limit")
  {
    constexpr size_t bytes = 64 * 1024;
    pool.hold_at_most(3 * bytes);
    auto *small = get(bytes / 2);
    auto *live = get(bytes / 2);
    small[0] = live[0] = 1;
    auto *first = get(bytes);
    auto *second = get(bytes);
    first[0] = second[0] = 1;
    pool.give_back(first, Memory_Pool::class_of(bytes));
    pool.give_back(second, Memory_Pool::class_of(bytes));
    pool.give_back(small, Memory_Pool::class_of(bytes / 2));
    // At the limit all three idle pieces retain their pages.
    auto *cached = get(bytes);
    CHECK(cached[0] == 1);
    pool.give_back(cached, Memory_Pool::class_of(bytes));

    // A new class puts the pool over the limit. Both larger free
    // pieces lose their pages. The live and smaller pieces do not.
    auto *extra = get(bytes / 4);
    extra[0] = 1;
    CHECK(live[0] == 1);
    CHECK(get(bytes / 2)[0] == 1);
    CHECK(get(bytes)[0] == 0);
    CHECK(get(bytes)[0] == 0);
  }

  SECTION("few mappings when a network library marks some pieces")
  {
    INFO("MPI's library can pin the memory of a message and mark it with "
         "MADV_DONTFORK. A process that has more than 65530 mappings dies.");
    const int num_pieces = 2000;
    const size_t bytes = GENERATE(50000, 160000);
    CAPTURE(bytes);
    const size_t before = num_mappings();
    const auto advise = [&](char *const piece, const int advice) {
      REQUIRE(madvise(piece, (bytes + 4095) / 4096 * 4096, advice) == 0);
    };
    std::vector<char *> messages;
    for(int i = 0; i < num_pieces; ++i)
      {
        char *const piece = get(bytes);
        piece[0] = 1;
        if(i % 2 == 0)
          {
            advise(piece, MADV_DONTFORK);
            messages.push_back(piece);
          }
      }
    CHECK(num_mappings() < before + 50);

    INFO("The library takes its marks away again");
    for(char *const piece : messages)
      advise(piece, MADV_DOFORK);
    CHECK(num_mappings() > before + num_pieces / 2);
    pool.exclude_areas_from_fork();
    CHECK(num_mappings() < before + 50);
  }
#endif
}
