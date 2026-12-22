// Just enough of TreeSearch's types to compile score_hierarchy_block() on its own (see run.sh).
#include <vector>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <initializer_list>
static inline int ctz64(uint64_t x){return __builtin_ctzll(x);}
struct TreeState{int n_tip,n_internal,n_node;std::vector<int> parent,left,right,postorder;};
struct HierarchyBlock{int primary_char;std::vector<int> secondary_chars;int n_secondaries;int absent_state=-1;};
