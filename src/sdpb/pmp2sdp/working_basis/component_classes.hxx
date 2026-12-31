#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

namespace Sdpb
{
// An entry (r, s) of the matrix of a block, as one number: a place where a
// component of the functional can enter a program
using Block_Entry = uint64_t;
inline Block_Entry to_block_entry(const size_t block_index, const size_t pair)
{
  return (static_cast<Block_Entry>(block_index) << 32) + pair;
}

// Components of the functional, and the blocks' entries where they are not
// zero, both in increasing order
struct Component_Class
{
  std::vector<Block_Entry> entries;
  std::vector<size_t> components;
};

// Divides the components into classes, so that the entries of two classes are
// either disjoint, or those of one contain those of the other. At first a
// class is the components that have the same entries; two classes whose entries
// overlap otherwise are then made one.
// entries: for each component, in increasing order.
// The classes are in the order of their numbers of entries: a class comes after
// all classes whose entries it contains.
std::vector<Component_Class>
make_component_classes(const std::vector<std::vector<Block_Entry>> &entries);

// The components of the classes before classes[index] whose entries it
// contains, class after class
std::vector<size_t>
components_below(const std::vector<Component_Class> &classes, size_t index);

// The diagonal blocks of the Gram matrix, largest first. Within a block,
// components of a class come after the components of all classes below it.
std::vector<std::vector<size_t>>
gram_blocks(const std::vector<Component_Class> &classes,
            size_t num_components);
}
