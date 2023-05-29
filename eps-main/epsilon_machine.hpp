#ifndef _EPSILON_MACHINE_H_
#define _EPSILON_MACHINE_H_

#include "std_lib.hpp"
#include "disjoint_set_union.hpp"
#include "math_func.hpp"


class eps_machine {
	string name, mode, observation_sequence_file;
	int alphabet_size, number_of_states;
	int history_length, length_of_future;
	int total_number_of_occurrences_of_states, total_number_of_letters;
	double delta_t, observation_interval = 0.002;
	bool minimized;
	string equivalence_condition, short_eq_condition;

	vector<string> state_word; // state_word[i] - the word that corresponds to the state i
	//for an equivalence class, a string consisting of a concatenation of words separated by spaces
	set<pair<long long, int>> state_num; //consists of pairs {state_mask, state_number}
	//state_mask is a mask of word from the pre-epsilon machine
	//states of pre epsilon machine that fall into the same equivalence class have the state_number
	vector<vector<int>> transition;
	vector<vector<double>> probability;

	vector<int> number_of_occurrences_of_state;
	vector<int> number_of_occurrences_of_state_at_the_end_of_the_line;
	vector<vector<int>> number_of_occurrences_of_the_event_after_the_state;
	vector<int> number_of_occurrences_of_letter_in_data;
	set<int> dead_states;

	void resize() {
		state_word = vector<string>(number_of_states);
		transition = vector<vector<int>>(number_of_states, vector<int>(alphabet_size, 0));
		probability = vector<vector<double>>(number_of_states, vector<double>(alphabet_size, 0));

		number_of_occurrences_of_state = vector<int>(number_of_states, 0);
		number_of_occurrences_of_state_at_the_end_of_the_line = vector<int>(number_of_states, 0);
		number_of_occurrences_of_the_event_after_the_state = vector<vector<int>>(number_of_states, vector<int>(alphabet_size, 0));
	}

	long long get_mask(string word) {
		if (word == "IMPOSSIBLE") return -1;
		if (word == "UNKNOWN") return binpow(alphabet_size, history_length);
		long long mask = 0;
		for (int j = 0; j < history_length; j++) {
			mask *= alphabet_size;
			mask += (word[j] - 'A');
		}
		return mask;
	}
	
	string get_words_from_the_state(int i) { return state_word[i]; }

	long long get_next_mask(long long mask, int event) {
		mask %= binpow(alphabet_size, history_length - 1);
		mask *= alphabet_size;
		mask += event;
		return mask;
	}
	//ATTENTION! this function returns the number of result state after intuitive transition
	//IF THIS STATE IS PRESENT in PRE eps machine
	//otherwise it returns -1, instead of 'IMPOSSIBLE' state - 0
	int get_intuitive_transition(int number_of_state, int event) {
		long long mask = get_mask(state_word[number_of_state]);
		return get_number_of_state(get_next_mask(mask, event));
	}

	//returns true/false result of comparison of states x and y
	bool check_direct_equivalence_of_states(int x, int y, bool checking_transition_probabilities, bool strict, bool only_for_maximum_length);
	//"checking_transition_probabilities == true" means using pairwise comparison
	//of transition probabilities on the path, given by certain future 
	//(iterates though all futures with length up to maximum)
	//
	//othervise "checking_transition_probabilities == false" computational method of comparison is used
	//for this method parameters "strict" and "only_for_maximum_length" are specified
	//
	bool pairwise_transition_probabilities_comparison(int x, int y, int cur_length_of_future, bool ok = true);
	bool computational_strict_comparison(int x, int y, double px, double py, int cur_length_of_future, bool only_for_maximum_length, bool ok = true);
	bool computational_non_strict_comparison(int x, int y, bool only_for_maximum_length);
	void calc_sum(int x, int y, double px, double py, int cur_length_of_future, vector<double>& s, bool only_for_maximum_length);
	//
	void merge(disjoint_set_union& eq_classes, int x, int y, vector<vector<int>>& transition_from_class);

	//calculates probability of certain future (given the mask of future string) recursively
	// returns the number of the final state and the probability of this future
	pair<int, double> p(int state, long long future, int cur_length_of_future);

	pair<pair<int, int>, double> get_line_log_likelihood(string s);
	
	bool define_minified_version(disjoint_set_union& eq_classes, vector<vector<int>>& transition_from_class);

public:

	string get_word(long long mask) {
		if (mask == -1) return "IMPOSSIBLE";
		if (mask == binpow(alphabet_size, history_length)) return "UNKNOWN";
		string word;
		for (int i = 0; i < history_length; i++) {
			word += 'A' + mask % alphabet_size;
			mask /= alphabet_size;
		}
		reverse(word.begin(), word.end());
		return word;
	}

	int get_number_of_state(string word) {
		return get_number_of_state(get_mask(word));
	}
	int get_number_of_state(long long mask) {
		auto lb = state_num.lower_bound({ mask, -1 });
		if (lb == state_num.end() || lb->first != mask) return -1;
		else return lb->second;
	}

	string get_name() { return name; }
	int get_alphabet_size() { return alphabet_size; }
	int get_history_length() { return history_length; }
	int get_number_of_states() { return number_of_states; }
	int get_transition(int state, int event) { return transition[state][event]; }
	double get_probability(int state, int event) { return probability[state][event]; }
	int get_total_number_of_occurrences_of_states() { return total_number_of_occurrences_of_states; }
	int get_number_of_occurrences_of_state(int num) { return number_of_occurrences_of_state[num]; }
	int get_number_of_occurrences_of_event_after_the_state(int num, int ev) { return number_of_occurrences_of_the_event_after_the_state[num][ev]; }
	string  get_observation_sequence_file() { return observation_sequence_file; }
	string find_equivalence_condition(bool checking_transition_probabilities, bool strict_comparison_condition, bool check_only_for_maximum_length);
	string find_short_eq_condition(bool checking_transition_probabilities , bool strict_comparison_condition, bool check_only_for_maximum_length );
	
	string get_equivalence_condition() { return equivalence_condition; };
	string get_short_eq_condition() { return short_eq_condition; };

	void change_name(string new_name) { name = new_name; }

	pair<pair<int, int>, pair<double, double>> get_file_log_likelihood(vector<string>& input_file);

	bool build(string nm, filesystem::path input_file, int L, string initial_mode);
	bool minimize(int length_of_future, double delta_t, bool checking_transition_probabilities = true, bool strict_comparison_condition = true, bool check_only_for_maximum_length = true);

	friend double epsilon_distance(eps_machine EPS1, eps_machine EPS2);
	friend double jaccard_distance_occurrence(eps_machine EPS1, eps_machine EPS2);
	//friend void build_and_find_initial_states_for_sequences(filesystem::path sequences_of_observations_path, filesystem::path string_set_path, string output_path, int L, int l, double delta_t);

	void make_DOT(string output_path, bool labeled, bool without_impossible_state, int precision = 2);
	void make_GAP(string output_path);
	void make_LOOKUP(string output_path);
	void make_JSON(string output_path);
	void print_all(string output_path);

	friend void  to_json(json& j, const eps_machine& eps);
	friend void  from_json(const json& j, eps_machine& eps);
	//friend void minimization_states_dendrogram(set_of_machines eps_set, deque<double> deltas, filesystem::path output_path);
};
#endif // !_EPSILON_MACHINE_H_

