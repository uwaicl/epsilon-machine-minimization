// Waterloo Algebraic Intelligence and Computation Lab
// Diretor: Prof. Chrystopher L. Nehaniv    
//
// Written by MITACS Intern Hanna Derets
// 2021

#include <iostream>
#include <fstream>
#include <algorithm>
#include <windows.h>
#include <math.h>
#include <vector>
#include <string>
#include <iomanip>
#include <ctime>
#include <set>
#include <map>

using namespace std;


long long binpow(long long a, int n) {
	if (n == 0) return 1;
	if (n & 1) return binpow(a, n - 1) * a;
	long long b = binpow(a, n / 2);
	return b * b;
}

class eps_machine;

class eps_machine {
protected:
	int alphabet_size, number_of_states, history_length, total_number_of_states;
	vector<string> state_word;
	set<pair<int, int>> state_num;
	vector<vector<int>> transition;
	vector<vector<double>> probability;

	vector<int> number_of_occurrences_of_state, number_of_occurrences_of_state_at_the_end_of_the_line;
	vector<vector<int>> number_of_occurrences_of_the_event_after_the_state;
	vector<int> equivalence_class;
	//ATTENTION
	//vector equivalence_class contains ancestors of elements
	//in dsu, because of algorithm of its work
	//to get real number of class use dsu_get(i) instead of equivalence_class[i]
	vector<int> number_of_occurrences_of_letter_in_data;
	int total_number_of_letters, number_of_equivalence_classes;
	set<int> DEAD;
	string name;

	void resize();

	int get_next_mask(int mask, int event) {
		mask %= binpow(alphabet_size, history_length - 1);
		mask *= alphabet_size;
		mask += event;
		return mask;
	}
	//ATTENTION! this function returns the number of result state after intuitive transition
	//IF THIS STATE IS PRESENT in PRE eps machine
	//otherwise it returns -1, instead of 'IMPOSSIBLE' state - 0
	int get_intuitive_transition(int number_of_state, int event) {
		int mask = get_mask(state_word[number_of_state]);
		return get_number_of_state(get_next_mask(mask, event));
	}
	//read more about this functions in description (LaTeX file)
	int dsu_get(int x) {
		return ((equivalence_class[x] == x) ? x : equivalence_class[x] = dsu_get(equivalence_class[x]));
	}
	void dsu_unite(int x, int y) {
		int c1 = dsu_get(x), c2 = dsu_get(y);
		equivalence_class[c1] = c2;
	}

	//returns true/false result of comparison of states x and y
	//iterates though all futures of given length 
	//calculate probability of certain future and check equality 
	//according to corresponding condition 
	bool check_strict_equality(int x, int y, int length_of_the_future, double delta_t);
	bool check_equality(int x, int y, int length_of_the_future, double delta_t);

	//a similar function for checking the equality of probabilities of all lengths less than or equal to l
	//that is recursive comparison over the entire depth
	bool check_equality_over_entire_depth(int x, int y, int length_of_the_future, double delta_t);
	bool check_strict_equality_over_entire_depth(int x, int y, double px, double py, int length_of_the_future, double delta_t, bool ok);
	void calc_sum(int x, int y, double px, double py, int length_of_the_future, vector<double>& s);

	//other type of comparison - one by one through entire depth without multiplication
	bool check_equality_one_by_one(int x, int y, int length_of_the_future, double delta_t, bool ok);

	void merge(int x, int y);
	//function that calculates probability of certain future (given the mask of future string) recursively
	pair<int, double> p(int state, int future, int length_of_the_future); // returns the number of the final state and the probability of this future
	void define_epsilon_machine(eps_machine PEM, string nm);

public:

	int get_alphabet_size() { return alphabet_size; }
	string get_name() { return name; }
	int get_number_of_states() { return number_of_states; }
	int get_transition(int state, int event) { return transition[state][event]; }
	double get_probability(int state, int event) { return probability[state][event]; }
	int get_mask(string word) {
		if (word == "IMPOSSIBLE") return -1;
		if (word == "UNKNOWN") return binpow(alphabet_size, history_length);
		int mask = 0;
		for (int j = 0; j < history_length; j++) {
			mask *= alphabet_size;
			mask += (word[j] - 'A');
		}
		return mask;
	}
	string get_word(int mask) {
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
	int get_number_of_state(int mask) {
		auto lb = state_num.lower_bound({ mask, -1 });
		if (lb == state_num.end() || lb->first != mask) return -1;
		else return lb->second;
	}
	string get_words_from_the_state(int i) { return state_word[i]; }

	void build(string nm, vector<string>& input_data, int L);
	eps_machine minimize_once(string nm, int length_of_future, double delta_t, bool use_strict_condition = false);
	double distance(eps_machine EPS);
	eps_machine minimize(string nm, int length_of_future, double delta_t, bool use_strict_condition = false);

	void make_DOT(bool labeled, bool without_impossible_state);
	void make_GAP();
	void print(int i = 0);
	void print_dead();
	void make_txt_GAP_transformations();
};



void eps_machine::resize() {
	state_word = vector<string>(number_of_states);
	transition = vector<vector<int>>(number_of_states, vector<int>(alphabet_size, 0));
	probability = vector<vector<double>>(number_of_states, vector<double>(alphabet_size, 0));

	number_of_occurrences_of_state = vector<int>(number_of_states, 0);
	number_of_occurrences_of_state_at_the_end_of_the_line = vector<int>(number_of_states, 0);
	number_of_occurrences_of_the_event_after_the_state = vector<vector<int>>(number_of_states, vector<int>(alphabet_size, 0));
	equivalence_class = vector<int>(number_of_states, 0);
}

void eps_machine::merge(int x, int y) {
	if (dsu_get(x) == dsu_get(y)) return;
	dsu_unite(x, y);
	//cout << "unite " << state_word[x] << " " << state_word[y] << " class = " << dsu_get(x) << endl;
	for (int event = 0; event < alphabet_size; event++) {
		// if transition from united parents (with current event) to at least one child
		// leads to "IMPOSSIBLE" or "UNKNOWN" state
		// then we don't have to unite children of this transitions 
		int child_1 = transition[x][event], child_2 = transition[y][event];
		if (child_1 == 0 || child_2 == 0 || child_1 == number_of_states - 1 || child_2 == number_of_states - 1) continue; //skip merge down
		merge(child_1, child_2);
	}
}

pair<int, double> eps_machine::p(int state, int future, int length_of_the_future) {// returns the number of the final state and the probability of this future
	if (length_of_the_future == 0) return  { state, 1 };
	auto prev = p(state, future / alphabet_size, length_of_the_future - 1);
	return { transition[prev.first][future % alphabet_size], prev.second * probability[prev.first][future % alphabet_size] };
}

bool eps_machine::check_equality_one_by_one(int x, int y, int length_of_the_future, double delta_t, bool ok) {
	if (!ok) return false;
	for (int ev = 0; ev < alphabet_size && ok; ev++) {
		ok &= abs(probability[x][ev] - probability[y][ev]) < delta_t;
		if (length_of_the_future > 1 && probability[x][ev] > 1e-8 && probability[y][ev] > 1e-8)
			ok &= check_equality_one_by_one(transition[x][ev], transition[y][ev], length_of_the_future - 1, delta_t, ok);
	}
	return ok;
}

bool eps_machine::check_strict_equality(int x, int y, int length_of_the_future, double delta_t) {
	bool ok = true;
	for (int mask = 0; ok && mask < binpow(alphabet_size, length_of_the_future); mask++) {
		double px = p(x, mask, length_of_the_future).second;
		double py = p(y, mask, length_of_the_future).second;
		ok &= abs(px - py) < delta_t;
	}
	return ok;
};

bool eps_machine::check_equality(int x, int y, int length_of_the_future, double delta_t) {
	double sum = 0;
	for (int mask = 0; mask < binpow(alphabet_size, length_of_the_future); mask++) {
		double px = p(x, mask, length_of_the_future).second;
		double py = p(y, mask, length_of_the_future).second;
		sum += abs(px - py);
	}
	return sum < delta_t;
};

bool eps_machine::check_equality_over_entire_depth(int x, int y, int length_of_the_future, double delta_t) {
	vector<double> sum_abs(length_of_the_future + 1, 0);
	calc_sum(x, y, 1, 1, length_of_the_future, sum_abs);
	bool ok = true;
	for (auto x : sum_abs) {
		ok &= x < delta_t;
	}
	return ok;
};
void eps_machine::calc_sum(int x, int y, double px, double py, int length_of_the_future, vector<double>& s) {
	for (int ev = 0; ev < alphabet_size; ev++) {
		s[length_of_the_future] += abs(px * probability[x][ev] - py * probability[y][ev]);
		if (length_of_the_future > 1)
			calc_sum(transition[x][ev], transition[y][ev], px * probability[x][ev], py * probability[y][ev], length_of_the_future - 1, s);
	}
};

bool eps_machine::check_strict_equality_over_entire_depth(int x, int y, double px, double py, int length_of_the_future, double delta_t, bool ok) {
	if (!ok) return false;
	for (int ev = 0; ev < alphabet_size && ok; ev++) {
		ok &= abs(px * probability[x][ev] - py * probability[y][ev]) < delta_t;
		//cout << " ev = " << ev << " ok = " << ok << " ";
		if (length_of_the_future > 1)
			ok &= check_strict_equality_over_entire_depth(transition[x][ev], transition[y][ev], px * probability[x][ev], py * probability[y][ev], length_of_the_future - 1, delta_t, ok);
	}
	return ok;
};

void eps_machine::build(string nm, vector<string>& input_data, int L) {
	name = nm;
	history_length = L;
	int N = input_data.size();
	//determining the length of the alphabet and counting the number of letters
	total_number_of_states = total_number_of_letters = alphabet_size = 0;
	number_of_occurrences_of_letter_in_data = vector<int>(27, 0);
	for (int i = 0; i < N; i++) {
		int n = input_data[i].length();
		total_number_of_states += n - history_length + 1;
		total_number_of_letters += n;
		for (int j = 0; j < n; j++) {
			number_of_occurrences_of_letter_in_data[input_data[i][j] - 'A']++;
			alphabet_size = max(alphabet_size, input_data[i][j] - 'A' + 1);
		}
	}
	//DETERMINING STATES AND THEIR NUMBERS
	//firstly we put all states int the set "state_mask"
	//after it we give them numbers in lexicographical order
	//and remember this information in "state_num" set

	set<int> state_mask;

	for (int i = 0; i < N; i++) {
		int n = input_data[i].length();
		//first state
		int current_state = get_mask(input_data[i].substr(0, history_length));
		state_mask.insert(current_state);
		//
		for (int j = history_length; j < n; j++) {
			//next state:
			current_state = get_next_mask(current_state, input_data[i][j] - 'A');
			state_mask.insert(current_state);
		}
	}

	number_of_states = 0;
	for (auto x : state_mask) {
		number_of_states++;
		state_num.insert({ x, number_of_states });
	}
	number_of_states += 2;

	state_num.insert({ get_mask("IMPOSSIBLE"), 0 });
	state_num.insert({ get_mask("UNKNOWN"), number_of_states - 1 });

	resize();

	for (auto x : state_num)
		state_word[x.second] = get_word(x.first);

	for (int i = 0; i < number_of_states; i++) {
		equivalence_class[i] = i;
	}

	//COUNTING THE NUMBER OF OCCURRENCES OF STATES AND LETTERS AFTER THEM IN LINES
	for (int i = 0; i < N; i++) {
		int n = input_data[i].size();
		int current_state = get_mask(input_data[i].substr(0, history_length));
		for (int j = history_length - 1; j < n; j++) {
			int num = get_number_of_state(current_state);
			number_of_occurrences_of_state[num]++;
			if (j + 1 < n) {
				number_of_occurrences_of_the_event_after_the_state[num][input_data[i][j + 1] - 'A']++;
				//next state:
				current_state = get_next_mask(current_state, input_data[i][j + 1] - 'A');
			}
			else number_of_occurrences_of_state_at_the_end_of_the_line[num]++;
		}
	}

	// DETERMINING TRANSITIONS AND PROBABILITIES
	for (int state = 0; state < number_of_states; state++) {
		for (int event = 0; event < alphabet_size; event++) {
			if (state == 0) { //IMPOSSIBLE
				transition[state][event] = state;
				probability[state][event] = 1.0 / alphabet_size;
			}
			else if (state == number_of_states - 1) { //UNKNOWN
				transition[state][event] = state;
				probability[state][event] = 1.0 * number_of_occurrences_of_letter_in_data[event] / total_number_of_letters;
			}
			else { //REAL STATE
				if (number_of_occurrences_of_state[state] == number_of_occurrences_of_state_at_the_end_of_the_line[state]) { //DEAD STATE
					DEAD.insert(state);
					transition[state][event] = number_of_states - 1; // to UNKNOWN
					probability[state][event] = 1.0 / alphabet_size;
				}
				else if (number_of_occurrences_of_the_event_after_the_state[state][event] == 0) { // this transition is not possible
					transition[state][event] = probability[state][event] = 0; // to IMPOSSIBLE
				}
				else {
					//here we use this function, because we shure that this transition exists
					transition[state][event] = get_intuitive_transition(state, event);
					probability[state][event] = 1.0 * number_of_occurrences_of_the_event_after_the_state[state][event] / (number_of_occurrences_of_state[state] - number_of_occurrences_of_state_at_the_end_of_the_line[state]);
				}
			}
		}
	}
};

eps_machine eps_machine::minimize_once(string nm, int length_of_future, double delta_t, bool use_strict_condition) {
	//for each element set it's ancestor in equivalence union to itself
	//means all states are disjoint in different classes
	for (int i = 0; i < number_of_states; i++) equivalence_class[i] = i;

	for (int i = 1; i + 1 < number_of_states; i++) {
		//cout << "minimize: " << i << endl; //output for debug
		for (int j = i + 1; j + 1 < number_of_states; j++) {
			if (dsu_get(i) == dsu_get(j)) continue; // they are already merged

			//approach #1:
			//checking equality of the futures of length "length_of_future" with calculation of the probabilities
			//bool equivalent = (use_strict_condition ? check_strict_equality(i, j, length_of_future, delta_t) : check_equality(i, j, length_of_future, delta_t));

			//approach #2:
			//checking equality of the futures over the entire depth (up to "length_of_future") with calculation of the probabilities
			//bool equivalent = (use_strict_condition ? check_strict_equality_over_entire_depth(i, j, 1, 1, length_of_future, delta_t, true) : check_equality_over_entire_depth(i, j, length_of_future, delta_t));

			//approach #3:
			//checking equality of the futures over the entire depth (up to "length_of_future") 
			//without calculation of the probabilities of the futures - only comparing probabilities of transitions
			bool equivalent = check_equality_one_by_one(i, j, length_of_future, delta_t, true);

			// output for debug
			//cout << state_word[i] << " " << state_word[j] << " eq = " << equivalent;		
			/*
			if (DEAD.find(i) != DEAD.end() && DEAD.find(j) != DEAD.end()) {//both i and j are dead states
				cout << "equality of " << state_word[i] << " and " << state_word[j] << " = " << equivalent << endl;
			}
			*/

			if (equivalent) {
				merge(i, j);
			}
		}
	}
	//the correct value of equivalence_class[i] is the root ancestor - dsu_get(i)
	for (int i = 0; i < number_of_states; i++) {
		equivalence_class[i] = dsu_get(i);
	}
	//RENUMBERING
	map<int, int> equivalence_class_number;
	for (int i = 0; i < number_of_states; i++) {
		equivalence_class_number[equivalence_class[i]] = equivalence_class[i];
	}
	number_of_equivalence_classes = 0;
	for (auto cur_class = equivalence_class_number.begin(); cur_class != equivalence_class_number.end(); ++cur_class) {
		cur_class->second = number_of_equivalence_classes;
		number_of_equivalence_classes++;
	}
	for (int i = 0; i < number_of_states; i++) {
		equivalence_class[i] = equivalence_class_number[equivalence_class[i]];
	}
	//
	eps_machine res;
	res.define_epsilon_machine(*this, nm);
	return res;
};

void eps_machine::define_epsilon_machine(eps_machine PRE, string nm) {
	//defines the minimized epsilon machine according to the pre epsilon machine
	name = nm;
	number_of_states = PRE.number_of_equivalence_classes;
	alphabet_size = PRE.alphabet_size;
	history_length = PRE.history_length;
	total_number_of_states = PRE.total_number_of_states;
	total_number_of_letters = PRE.total_number_of_letters;
	number_of_occurrences_of_letter_in_data = PRE.number_of_occurrences_of_letter_in_data;
	resize();

	for (int i = 0; i < number_of_states; i++) {
		equivalence_class[i] = i;
	}

	for (auto cur : PRE.state_num) {
		int state_mask = cur.first, pre_num = cur.second;
		int new_num = PRE.equivalence_class[pre_num];
		state_num.insert({ state_mask, new_num });
		if (state_word[new_num].empty())
			state_word[new_num] += get_word(state_mask);
		else
			state_word[new_num] += " " + get_word(state_mask);
	}

	// counting the number of occurrences of classes and letters after them
	for (int i = 0; i < PRE.number_of_states; i++) {
		int eq_class = PRE.equivalence_class[i];
		number_of_occurrences_of_state[eq_class] += PRE.number_of_occurrences_of_state[i];
		number_of_occurrences_of_state_at_the_end_of_the_line[eq_class] += PRE.number_of_occurrences_of_state_at_the_end_of_the_line[i];
		for (int ev = 0; ev < PRE.alphabet_size; ev++) {
			number_of_occurrences_of_the_event_after_the_state[eq_class][ev] += PRE.number_of_occurrences_of_the_event_after_the_state[i][ev];
		}
	}
	//
	// DETERMINING TRANSITIONS
	for (int i = 0; i < PRE.number_of_states; i++) {
		for (int event = 0; event < PRE.alphabet_size; event++) {
			int new_s1 = PRE.equivalence_class[i], new_s2 = PRE.equivalence_class[PRE.transition[i][event]];
			if ((PRE.transition[i][event] != 0 && PRE.transition[i][event] != PRE.number_of_states - 1) || transition[new_s1][event] == 0)
				transition[new_s1][event] = new_s2;
		}
	}
	//DETERMINING PROBABILITIES
	for (int state = 0; state < number_of_states; state++) {
		for (int event = 0; event < alphabet_size; event++) {
			if (state == 0) { //IMPOSSIBLE
				probability[state][event] = 1.0 / alphabet_size;
			}
			else if (state == number_of_states - 1) { //UNKNOWN
				probability[state][event] = 1.0 * number_of_occurrences_of_letter_in_data[event] / total_number_of_letters;
			}
			else { //REAL STATE
				if (number_of_occurrences_of_state[state] == number_of_occurrences_of_state_at_the_end_of_the_line[state])//dead class
				{
					probability[state][event] = 1.0 / alphabet_size;
					DEAD.insert(state);
					//cout << "eps dead: " << EPS->state_word[state] << endl; //output for debug
				}
				else
					probability[state][event] = 1.0 * number_of_occurrences_of_the_event_after_the_state[state][event] / (number_of_occurrences_of_state[state] - number_of_occurrences_of_state_at_the_end_of_the_line[state]);
			}
		}
	}
}

eps_machine eps_machine::minimize(string nm, int length_of_future, double delta_t, bool use_strict_condition) {
	ofstream fout; fout.open(name + " steps.txt");
	int prev_number_of_states, i = 0;
	eps_machine EM = minimize_once(nm, length_of_future, 0, use_strict_condition);
	do {
		prev_number_of_states = EM.number_of_states;
		cout << "i = " << i << " n = " << prev_number_of_states << endl;
		fout << "i = " << i << " n = " << prev_number_of_states << endl;
		EM.print(i);
		EM = EM.minimize_once(nm, length_of_future, delta_t, use_strict_condition);
		i++;
	} while (EM.number_of_states < prev_number_of_states);
	return EM;
	fout.close();
};

void eps_machine::make_DOT(bool labeled, bool without_impossible_state) {
	ofstream fout;
	fout.open(name + ".dot");
	fout << "digraph " << name << " {" << endl;
	fout << "size = \"6,8.5\"\nratio = \"fill\"" << endl;
	fout << "node [shape = circle];\nnode [fontsize = 24];\nedge [fontsize = 24];\n";
	for (int i = 0; i < number_of_states; i++) {
		if (without_impossible_state && i == 0) continue;
		for (int ev = 0; ev < alphabet_size; ev++) {
			if (without_impossible_state && transition[i][ev] == 0) continue;
			if (labeled)
				fout << "\"" << state_word[i] << "\"" << " -> " << "\"" << state_word[transition[i][ev]] << "\"" << " [label = \"" << char('A' + ev) << ": " << fixed << setprecision(2) << probability[i][ev] << " \"];" << endl;
			else fout << i << " -> " << "\"" << transition[i][ev] << "\"" << " [label = \"" << char('A' + ev) << ": " << fixed << setprecision(2) << probability[i][ev] << " \"];" << endl;
		}
	}
	fout << "}" << endl;
	fout.close();
};

/*


# Epsilon Machine Constructed from C01_R2_MW1_peak_h3_ch with maximum history length 6 and future length  5.
#  with threshold delta for for causal state merging: 0.01  
#  unification criterion: step-by-step for each future length with all probabilities differing less than threshold delta.
#
# GAP code generated by epsilon-machine-minimization by Hanna Derets and Chrystopher Nehaniv
# University of Waterloo Algebraic Intelligence Lab (2021)
#
# Transitions are Transformations t<i>  where <i> is member of the alphabet ABCD .
#  (These generate the transformation semigroup of the epsilon-machine.) 
#
# Probabilities of transitions t<i> occurring are in state-indexed Lists p<i> where <i> is member of the alphabet ABCD .
#  (That is, the state j transition <i> occurs with probability given by the jth element of List p<i>.) 
# Number of Causal States : 3 "real" states 
#                          +1 unreachable "impossible" state (state 1) 
#                          +1 the "unknown state" (state 5) 
#                           for a total of 5 Causal states.
# 

*/
void eps_machine::make_GAP() {
	ofstream fout;
	fout.open(name + ".g");
	for (int ev = 0; ev < alphabet_size; ev++) {
		fout << "t" << char('A' + ev) << " := Transformation([";
		for (int i = 0; i < number_of_states; i++) {
			fout << transition[i][ev] + 1;
			if (i + 1 != number_of_states) fout << ",";
		}
		fout << "]);" << endl;
	}


	for (int ev = 0; ev < alphabet_size; ev++) {
		fout << "p" << char('A' + ev) << " := [";
		for (int i = 0; i < number_of_states; i++) {
			fout << setiosflags(ios::left) << setw(7) <<  fixed << setprecision(16) << probability[i][ev];
			if (i + 1 != number_of_states) fout << ", ";
		}
		fout << "];" << endl;
	}
	fout.close();
};

void eps_machine::make_txt_GAP_transformations() {
	ofstream fout;
	fout.open(name + ".txt");
	for (int ev = 0; ev < alphabet_size; ev++) {
		fout << "t" << char('A' + ev) << " := [";
		for (int i = 0; i < number_of_states; i++) {
			fout << transition[i][ev] + 1;
			if (i + 1 != number_of_states) fout << ",";
		}
		fout << "];" << endl;
	}
	fout.close();
};

void eps_machine::print(int i) {
	ofstream fout;
	fout.open(name + "_desc_" + to_string(i) + ".txt");
	fout << "Alphabet size = " << alphabet_size << ", history length = " << history_length << endl;
	fout << "States: " << endl;
	for (int i = 0; i < number_of_states; i++) {
		fout << i << ": " << state_word[i] << endl;
	}
	fout << "\nTransitions \t";
	for (int ev = 0; ev < alphabet_size; ev++) {
		fout << char('A' + ev) << "\t";
	}
	fout << endl;
	for (int i = 0; i < number_of_states; i++) {
		fout << i << ":\t\t";
		for (int ev = 0; ev < alphabet_size; ev++) {
			fout << transition[i][ev] << "\t";
		}
		fout << endl;
	}
	fout << "\nProbabilities \t";
	for (int ev = 0; ev < alphabet_size; ev++) {
		fout << char('A' + ev) << "\t";
	}
	fout << endl;
	for (int i = 0; i < number_of_states; i++) {
		fout << i << ":\t\t";
		for (int ev = 0; ev < alphabet_size; ev++) {
			fout << setprecision(2) << probability[i][ev] << "\t";
		}
		fout << endl;
	}
	fout.close();
};

void eps_machine::print_dead() {
	if (DEAD.empty()) {
		cout << "No DEAD states!" << endl;
		return;
	}
	cout << "DEAD states: " << endl;
	for (auto x : DEAD) cout << x << " " << state_word[x] << " eq class = " << equivalence_class[x] << endl;
};



double eps_machine::distance(eps_machine EPS) {
	double d = 0;
	for (int mask = 0; mask < binpow(alphabet_size, history_length); mask++) {
		for (int event = 0; event < alphabet_size; event++) {
			int n1 = get_number_of_state(mask);
			int n2 = EPS.get_number_of_state(mask);
			double p1 = (n1 == -1 ? 0 : probability[n1][event]);
			double p2 = (n2 == -1 ? 0 : EPS.get_probability(n2, event));
			d += abs(p1 - p2);
		}
	}
	d /= binpow(alphabet_size, history_length);
	return d;
};

void dist_series(eps_machine PEM, string name, double delta_t_start, double delta_t_finish, double dt, int length_of_future) {
	ofstream dist;
	dist.open(name + "_Dist_l" + to_string(length_of_future) + "_delta_" + to_string(delta_t_start) + "_" + to_string(delta_t_finish) + ".txt");
	eps_machine EM;
	for (double delta_t = delta_t_start; delta_t <= delta_t_finish; delta_t += dt) {
		cout << delta_t << endl;
		EM = PEM.minimize(name + "EPS", length_of_future, delta_t, 0);
		dist << "delta_t = " << delta_t << " D = " << PEM.distance(EM) << endl;
	}
	dist.close();
}



void RUN(vector<string>& file_name, string mode, int L) {

	ofstream FL;
	FL.open("FileList_" + mode + ".txt");
	FL << "filelist := [";
	bool first_FL = true;
	vector<vector<string>> data(file_name.size());
	//read data
	for (int i = 0; i < file_name.size(); i++) {
		ifstream fin; fin.open(file_name[i] + ".txt");
		while (!fin.eof()) {
			string s; fin >> s;
			if (!s.empty()) data[i].push_back(s);
		}
		fin.close();
	}
	int A_size = 4;
	//PRE
	vector<eps_machine> PRE(file_name.size());
	for (int i = 0; i < file_name.size(); i++) {
		PRE[i].build(file_name[i] + "_L" + to_string(L), data[i], L);
	}
	//MIN
	vector<eps_machine> MIN(file_name.size());
	for (int i = 0; i < file_name.size(); i++) {
		for (double delta = 0.05; delta < 0.6; delta *= 2) {
			string eps_name = PRE[i].get_name() + "_l" + to_string(L) + "_d" + to_string(delta).substr(2, 2);
			MIN[i] = PRE[i].minimize(eps_name, L, delta);
			MIN[i].make_txt_GAP_transformations();
			MIN[i].print();
			FL << (!first_FL ? "," : "") << "\"" << eps_name + ".txt\"";
			first_FL = false;
		}
	}
	FL << "];";
	FL.close();
}

int main() {

	srand(time(0));

	vector<string> Meditators_MW_clock(10);
	Meditators_MW_clock[0] = "M01_R1_MW1_clock";
	Meditators_MW_clock[1] = "M01_R1_MW2_clock";
	Meditators_MW_clock[2] = "M02_R1_MW1_clock";
	Meditators_MW_clock[3] = "M02_R1_MW2_clock";
	Meditators_MW_clock[4] = "M03_R1_MW1_clock";
	Meditators_MW_clock[5] = "M03_R1_MW2_clock";
	Meditators_MW_clock[6] = "M04_R1_MW1_clock";
	Meditators_MW_clock[7] = "M04_R1_MW2_clock";
	Meditators_MW_clock[8] = "M05_R1_MW1_clock";
	Meditators_MW_clock[9] = "M05_R1_MW2_clock";

	vector<string> Meditators_MW_peak(10);
	Meditators_MW_peak[0] = "M01_R1_MW1_peak";
	Meditators_MW_peak[1] = "M01_R1_MW2_peak";
	Meditators_MW_peak[2] = "M02_R1_MW1_peak";
	Meditators_MW_peak[3] = "M02_R1_MW2_peak";
	Meditators_MW_peak[4] = "M03_R1_MW1_peak";
	Meditators_MW_peak[5] = "M03_R1_MW2_peak";
	Meditators_MW_peak[6] = "M04_R1_MW1_peak";
	Meditators_MW_peak[7] = "M04_R1_MW2_peak";
	Meditators_MW_peak[8] = "M05_R1_MW1_peak";
	Meditators_MW_peak[9] = "M05_R1_MW2_peak";

	vector<string> Meditators_MW_event(10);
	Meditators_MW_event[0] = "M01_R1_MW1_event";
	Meditators_MW_event[1] = "M01_R1_MW2_event";
	Meditators_MW_event[2] = "M02_R1_MW1_event";
	Meditators_MW_event[3] = "M02_R1_MW2_event";
	Meditators_MW_event[4] = "M03_R1_MW1_event";
	Meditators_MW_event[5] = "M03_R1_MW2_event";
	Meditators_MW_event[6] = "M04_R1_MW1_event";
	Meditators_MW_event[7] = "M04_R1_MW2_event";
	Meditators_MW_event[8] = "M05_R1_MW1_event";
	Meditators_MW_event[9] = "M05_R1_MW2_event";

	//int L = 5; 

	//RUN(Meditators_MW_clock, "clock", L);
	//RUN(Meditators_MW_event, "event", L);
	//RUN(Meditators_MW_peak, "peak", L);


	cout << "Hello world!" << endl;
}
