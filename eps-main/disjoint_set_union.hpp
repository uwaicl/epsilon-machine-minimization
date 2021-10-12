#ifndef _DISJOINT_SET_UNION_H_
#define _DISJOINT_SET_UNION_H_

#include "std_lib.hpp"

class disjoint_set_union {
	vector<int> parent;
	int size, partition_size;
	bool renumbered = false;
	map<int, int> number;
	void renumber() {
		number.clear();
		for (int i = 0; i < size; i++) {
			number[get(i)] = 0;
		}
		partition_size = 0;
		for (auto cur_union = number.begin(); cur_union != number.end(); ++cur_union) {
			cur_union->second = partition_size;
			partition_size++;
		}
		renumbered = true;
	}
public:
	disjoint_set_union(int sz) {
		size = sz; partition_size = 0;
		renumbered = false;
		parent = vector<int>(size);
		for (int i = 0; i < size; i++) parent[i] = i;
	}
	int get(int x) {
		if (parent[x] == x) return x;
		return parent[x] = get(parent[x]);
	}
	void unite(int x, int y) {
		renumbered = false;
		int c1 = get(x), c2 = get(y);
		if (rand() % 2)
			parent[c2] = c1;
		else
			parent[c1] = c2;
	}
	void reset_data() {
		for (int i = 0; i < size; i++) parent[i] = i;
		renumbered = false;
		number.clear();
	}
	map<int, int> get_renumbered_unions() {
		////
		//debug << "representatives: ";
		//for (int i = 0; i < size; i++) {
		//	debug << get(i) << " ";
		//}
		//debug << endl;
		//debug << "renumbered: ";
		//for (int i = 0; i < size; i++) {
		//	debug << number[get(i)] << " ";
		//}
		//debug << endl;
		////
		if (!renumbered) renumber();
		return number;
	}
	int get_partition_size() {
		if (!renumbered) renumber();
		return partition_size;
	}
};



#endif // !_DISJOINT_SET_UNION_H_

