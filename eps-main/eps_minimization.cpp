#include "std_lib.hpp"
#include "disjoint_set_union.hpp"
#include "epsilon_machine.hpp"

string eps_machine::find_equivalence_condition(bool checking_transition_probabilities, bool strict_comparison_condition, bool check_only_for_maximum_length) {
	string res;
	if (checking_transition_probabilities) {
		res = "pairwise_transition_probabilities_comparison";
	}
	else {
		if (strict_comparison_condition) {
			res = "computational_strict_comparison_";
		}
		else {
			res = "computational_non_strict_comparison_";
		}
		if (check_only_for_maximum_length) {
			res += "only_for_maximum_length";
		}
		else {
			res += "up_to_maximum_length";
		}
	}
	return res;
};
string eps_machine::find_short_eq_condition(bool checking_transition_probabilities, bool strict_comparison_condition, bool check_only_for_maximum_length) {
	string res;
	if (checking_transition_probabilities) {
		res= "ptp";
	}
	else {
		if (strict_comparison_condition) {
			res = "cs";
		}
		else {
			res = "cn";
		}
		if (check_only_for_maximum_length) {
			res += "o";
		}
		else {
			res += "u";
		}
	}
	return res;
};

bool eps_machine::minimize(int l, double delta, bool checking_transition_probabilities, bool strict_comparison_condition, bool check_only_for_maximum_length) {
	length_of_future = l; delta_t = delta; minimized = true;
	equivalence_condition = find_equivalence_condition(checking_transition_probabilities, strict_comparison_condition, check_only_for_maximum_length);
	short_eq_condition = find_short_eq_condition(checking_transition_probabilities, strict_comparison_condition, check_only_for_maximum_length);
	while (true) {
		disjoint_set_union eq_classes(number_of_states);
		vector<vector<int>> transition_from_class(number_of_states, vector<int>(alphabet_size));
		for (int i = 0; i < number_of_states; i++) {
			for (int j = 0; j < alphabet_size; j++) {
				transition_from_class[i][j] = transition[i][j];
			}
		}
		for (int i = 1; i + 1 < number_of_states; i++) {
			for (int j = i + 1; j + 1 < number_of_states; j++) {
				if (eq_classes.get(i) == eq_classes.get(j)) continue; // they are already merged

				bool equivalent = check_direct_equivalence_of_states(i, j, checking_transition_probabilities, strict_comparison_condition, check_only_for_maximum_length);
				if (equivalent) {
					merge(eq_classes, i, j, transition_from_class);
				}
			}
		}
		if (eq_classes.get_partition_size() == number_of_states) break; // no pair of equivalent states
		bool deterministic = define_minified_version(eq_classes, transition_from_class);
		if (!deterministic) { return false; }
	};
	//reordering equivalence classes
	vector<pair<long long, int >> new_order(number_of_states, { -1,-1 });
	for (auto it = state_num.begin(); it != state_num.end(); ++it) {
		if (new_order[it->second].second == -1 || new_order[it->second].first > it->first) 
			new_order[it->second] = make_pair(it->first, it->second);
	}
	sort(new_order.begin(), new_order.end());
	vector<string> new_state_word(number_of_states);
	for (int i = 0; i < number_of_states; i++) {
		int old_num = new_order[i].second;
		new_state_word[i] = state_word[old_num];
	}
	state_word = new_state_word;
	//
	return true;
};
void eps_machine::merge(disjoint_set_union& eq_classes, int x, int y, vector<vector<int>>& transition_from_class) {
	if (eq_classes.get(x) == eq_classes.get(y)) return;
	int representative_x = eq_classes.get(x);
	int representative_y = eq_classes.get(y);
	eq_classes.unite(x, y);
	vector<pair<int, int>> couples_of_kids_to_merge;
	for (int event = 0; event < alphabet_size; event++) {
		// if transition from united parents (with current event) to at least one child
		// leads to "IMPOSSIBLE" or "UNKNOWN" state
		// then we don't have to unite children of this transitions 
		int child_1 = transition_from_class[representative_x][event];
		int child_2 = transition_from_class[representative_y][event];
		bool real_child_1 = (child_1 != 0 && child_1 != number_of_states - 1);
		bool real_child_2 = (child_2 != 0 && child_2 != number_of_states - 1);
		if (real_child_1 && real_child_2)
			couples_of_kids_to_merge.push_back({ child_1, child_2 });
		else if (real_child_1)
			transition_from_class[eq_classes.get(x)][event] = child_1;
		else if (real_child_2)
			transition_from_class[eq_classes.get(x)][event] = child_2;
		else if (child_1 == number_of_states - 1 || child_2 == number_of_states - 1)
			transition_from_class[eq_classes.get(x)][event] = number_of_states - 1;
	}
	for (auto child : couples_of_kids_to_merge) {
		merge(eq_classes, child.first, child.second, transition_from_class);
	}
}

bool eps_machine::define_minified_version(disjoint_set_union& eq_classes, vector<vector<int>>& transition_from_class) {

	int new_size = eq_classes.get_partition_size();
	auto eq_num = eq_classes.get_renumbered_unions();

	vector<string> new_state_word(new_size);
	set<pair<long long, int>> new_state_num;
	vector<vector<int>> new_transition(new_size, vector<int>(alphabet_size, -1));
	vector<vector<double>> new_probability(new_size, vector<double>(alphabet_size, 0));

	vector<int> new_number_of_occurrences_of_state(new_size, 0), new_number_of_occurrences_of_state_at_the_end_of_the_line(new_size, 0);
	vector<vector<int>> new_number_of_occurrences_of_the_event_after_the_state(new_size, vector<int>(alphabet_size, 0));

	set<int> new_DEAD;

	for (auto cur = state_num.begin(); cur != state_num.end(); ++cur) {
		long long state_mask = cur->first, pre_num = cur->second;
		int new_num = eq_num[eq_classes.get(pre_num)];
		new_state_num.insert({ state_mask, new_num });
	}
	for (auto cur = new_state_num.begin(); cur != new_state_num.end(); ++cur) {
		long long state_mask = cur->first, state_num = cur->second;
		if (new_state_word[state_num].empty())
			new_state_word[state_num] += get_word(state_mask);
		else
			new_state_word[state_num] += " " + get_word(state_mask);
	}

	// counting the number of occurrences of classes and letters after them
	for (int i = 0; i < number_of_states; i++) {
		int eq_class_ = eq_num[eq_classes.get(i)];
		new_number_of_occurrences_of_state[eq_class_] += number_of_occurrences_of_state[i];
		new_number_of_occurrences_of_state_at_the_end_of_the_line[eq_class_] += number_of_occurrences_of_state_at_the_end_of_the_line[i];
		for (int ev = 0; ev < alphabet_size; ev++) {
			new_number_of_occurrences_of_the_event_after_the_state[eq_class_][ev] += number_of_occurrences_of_the_event_after_the_state[i][ev];
		}
	}
	//
	// DETERMINING TRANSITIONS
	bool deterministic = true;
	for (int i = 0; i < number_of_states; i++) {
		for (int event = 0; event < alphabet_size; event++) {
			int start_class = eq_num[eq_classes.get(i)], finish_class = eq_num[eq_classes.get(transition[i][event])];
			if (new_transition[start_class][event] == -1)
				new_transition[start_class][event] = finish_class;
			else {
				int prev = new_transition[start_class][event];
				if (prev != finish_class) {
					if (prev != 0 && prev != new_size - 1 && finish_class != 0 && finish_class != new_size - 1) {// different real transitions
						deterministic = false;
						//cout << "Error: different real transitions!" << endl;
						//exit(0);
					}
					else if (finish_class != 0 && finish_class != new_size - 1) new_transition[start_class][event] = finish_class; //the highest priority
					else if (finish_class == new_size - 1 && prev == 0) new_transition[start_class][event] = finish_class;//higher priority
				}
			}
		}
	}
	for (int i = 0; i < new_size; i++) {
		for (int event = 0; event < alphabet_size; event++) {
			if (new_transition[i][event] == -1) {
				deterministic = false;
				//cout << "Error: non determined transition from equivalence class!" << endl;
				//exit(0);
			}
		}
	}
	if (!deterministic) return false;
	//DETERMINING PROBABILITIES
	for (int state = 0; state < new_size; state++) {
		for (int event = 0; event < alphabet_size; event++) {
			if (state == 0) { //IMPOSSIBLE
				new_probability[state][event] = 1.0 / alphabet_size;
			}
			else if (state == new_size - 1) { //UNKNOWN
				new_probability[state][event] = 1.0 * number_of_occurrences_of_letter_in_data[event] / total_number_of_letters;
			}
			else { //REAL STATE
				if (new_number_of_occurrences_of_state[state] == new_number_of_occurrences_of_state_at_the_end_of_the_line[state])//dead class
				{
					new_probability[state][event] = 1.0 / alphabet_size;
					new_DEAD.insert(state);
				}
				else
					new_probability[state][event] = 1.0 * new_number_of_occurrences_of_the_event_after_the_state[state][event] / (new_number_of_occurrences_of_state[state] - new_number_of_occurrences_of_state_at_the_end_of_the_line[state]);
			}
		}
	}

	number_of_states = new_size;
	//resize();
	state_word = new_state_word;
	state_num = new_state_num;
	transition = new_transition;
	probability = new_probability;

	number_of_occurrences_of_state = new_number_of_occurrences_of_state;
	number_of_occurrences_of_state_at_the_end_of_the_line = new_number_of_occurrences_of_state_at_the_end_of_the_line;
	number_of_occurrences_of_the_event_after_the_state = new_number_of_occurrences_of_the_event_after_the_state;

	dead_states = new_DEAD;
	return true;
}