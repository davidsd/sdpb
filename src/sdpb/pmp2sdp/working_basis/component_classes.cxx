#include "component_classes.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <algorithm>
#include <iterator>
#include <map>
#include <optional>
#include <utility>

namespace Sdpb
{
namespace
{
bool contains(const std::vector<Block_Entry> &a,
              const std::vector<Block_Entry> &b)
{
  return std::includes(a.begin(), a.end(), b.begin(), b.end());
}

// Whether the entries have some in common, but neither contain the others
bool overlap(const std::vector<Block_Entry> &a,
             const std::vector<Block_Entry> &b)
{
  std::vector<Block_Entry> common;
  std::set_intersection(a.begin(), a.end(), b.begin(), b.end(),
                        std::back_inserter(common));
  return !common.empty() && common.size() != a.size()
         && common.size() != b.size();
}

Component_Class merge(const Component_Class &a, const Component_Class &b)
{
  Component_Class result;
  std::set_union(a.entries.begin(), a.entries.end(), b.entries.begin(),
                 b.entries.end(), std::back_inserter(result.entries));
  std::merge(a.components.begin(), a.components.end(), b.components.begin(),
             b.components.end(), std::back_inserter(result.components));
  return result;
}

std::optional<std::pair<size_t, size_t>>
find_overlap(const std::vector<Component_Class> &classes)
{
  for(size_t a = 0; a < classes.size(); ++a)
    for(size_t b = a + 1; b < classes.size(); ++b)
      if(overlap(classes[a].entries, classes[b].entries))
        return std::pair(a, b);
  return std::nullopt;
}
}

std::vector<Component_Class>
make_component_classes(const std::vector<std::vector<Block_Entry>> &entries)
{
  std::map<std::vector<Block_Entry>, std::vector<size_t>> components_by_entries;
  for(size_t n = 0; n < entries.size(); ++n)
    components_by_entries[entries[n]].push_back(n);
  std::vector<Component_Class> classes;
  for(const auto &[class_entries, components] : components_by_entries)
    classes.push_back({class_entries, components});

  while(const auto pair = find_overlap(classes))
    {
      const auto [a, b] = pair.value();
      classes[a] = merge(classes[a], classes[b]);
      classes.erase(classes.begin() + static_cast<std::ptrdiff_t>(b));
    }

  std::sort(classes.begin(), classes.end(),
            [](const Component_Class &a, const Component_Class &b) {
              return std::pair(a.entries.size(), a.components.front())
                     < std::pair(b.entries.size(), b.components.front());
            });
  return classes;
}

std::vector<size_t>
components_below(const std::vector<Component_Class> &classes,
                 const size_t index)
{
  std::vector<size_t> result;
  for(size_t below = 0; below < index; ++below)
    if(contains(classes.at(index).entries, classes[below].entries))
      result.insert(result.end(), classes[below].components.begin(),
                    classes[below].components.end());
  return result;
}

// A pair belongs to just one maximal class. Disjoint descendants have
// no common term and hence no coupling, even during elimination, since
// their common ancestors come last. One factorization in this order
// gives all the columns, including those of every descendant.
std::vector<std::vector<size_t>>
gram_blocks(const std::vector<Component_Class> &classes, const size_t size)
{
  std::vector<std::vector<size_t>> result;
  std::vector<bool> assigned(size);
  // A merge can make two equal sets of entries. The later class in the
  // existing order owns both, just as in components_below().
  for(size_t i = classes.size(); i-- > 0;)
    {
      const auto &components = classes[i].components;
      if(assigned.at(components.front()))
        continue;
      auto indices = components_below(classes, i);
      indices.insert(indices.end(), components.begin(), components.end());
      for(const auto index : indices)
        {
          SDPB_ASSERT(!assigned.at(index));
          assigned[index] = true;
        }
      result.emplace_back(std::move(indices));
    }
  // Give out the largest factorizations first.
  std::stable_sort(
    result.begin(), result.end(),
    [](const auto &a, const auto &b) { return a.size() > b.size(); });
  return result;
}
}
