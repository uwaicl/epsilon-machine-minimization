// Waterloo Algebraic Intelligence and Computation Lab
// Director: Prof. Chrystopher L. Nehaniv    
//
// Written by MITACS Intern Hanna Derets
// 2021

#include <filesystem>
#include <cstdlib>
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

//ofstream debug;

long long binpow(long long a, int n) {
	if (n == 0) return 1;
	if (n & 1) return binpow(a, n - 1) * a;
	long long b = binpow(a, n / 2);
	return b * b;
}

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

class eps_machine {
	string name;
	int alphabet_size, number_of_states;
	int history_length, length_of_future;
	int total_number_of_states, total_number_of_letters;
	double delta_t;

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
	set<int> DEAD;

	void resize();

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

	bool define_minified_version(disjoint_set_union& eq_classes, vector<vector<int>>& transition_from_class);

public:

	string get_name() { return name; }
	int get_alphabet_size() { return alphabet_size; }
	int get_history_length() { return history_length; }
	int get_number_of_states() { return number_of_states; }
	int get_transition(int state, int event) { return transition[state][event]; }
	double get_probability(int state, int event) { return probability[state][event]; }

	void change_name(string new_name) { name = new_name; }

	bool build(string nm, string filename, int L);
	bool minimize(int length_of_future, double delta_t, bool checking_transition_probabilities = true, bool strict_comparison_condition = true, bool check_only_for_maximum_length = true);

	friend double distance(eps_machine EPS1, eps_machine EPS2);

	void make_DOT(string output_path, bool labeled, bool without_impossible_state);
	void make_GAP(string output_path);
	void print(string output_path);
	void print_for_debug(string output_path, string filename);
	void print_dead();
};

class my_path {
	vector<string> directories;
	string path;
public:
	my_path(string initial_path) {
		filesystem::create_directory(initial_path);
		path = initial_path + "\\";
	}
	string get() { return path; }
	void add(string new_dir) {
		directories.push_back(new_dir);
		filesystem::create_directory(path + new_dir);
		path += new_dir + "\\";
	}
	void pop() {
		if (directories.empty()) return;
		path = path.substr(0, path.size() - directories.back().size() - 1);
		directories.pop_back();
	}
};

void process_the_input_data_file(string output_path, string input_path, string filename, int L, int l, double delta_t) {
	string eps_name = filename + "_L" + to_string(L) + "_l" + to_string(l) + "_d" + to_string(delta_t).substr(2, 3);
	eps_machine EM;
	bool successful_build = EM.build(eps_name, input_path, L);
	if (!successful_build) {
		cout << "Build error: The file cannot be opened, or the file contains the wrong data format. From file: " << endl;
		cout << input_path << endl;
		cout << "The input file must contain only uppercase letters of the Latin alphabet" << endl;
		exit(0);
	}
	bool successful_minimization = EM.minimize(l, delta_t);
	if (!successful_minimization) {
		cout << "Error: non deterministic minimization. From file:" << endl;
		cout << input_path << endl;
		cout << "Fatal error! Contact the creator!" << endl;
		exit(0);
	}
	EM.make_DOT(output_path, 0, 1);
	EM.make_GAP(output_path);
	EM.print(output_path);
	//
	//string perm; int s1, s2;
	//cin >> perm >> s1 >> s2;
	//permutation_group_description(output_path, filename, s1, s2, perm, EM);
}
void minimization_series_at_different_deltas(string output_path, string input_path, string filename, int L, int l, double delta_t_s, double delta_t_f, double delta_t_d) {
	string eps_name = filename + "_L" + to_string(L) + "_l" + to_string(l) + "_d_from" + to_string(delta_t_s).substr(2, 3) + "_to" + to_string(delta_t_f).substr(2, 3) + "_2";
	eps_machine EM;
	bool successful_build = EM.build(eps_name, input_path, L);
	if (!successful_build) {
		cout << "Build error: The file cannot be opened, or the file contains the wrong data format. From file: " << endl;
		cout << input_path << endl;
		cout << "The input file must contain only uppercase letters of the Latin alphabet" << endl;
		exit(0);
	}
	ofstream dist; dist.open(output_path + eps_name);
	for (double delta_t = delta_t_s; abs(delta_t_f + delta_t_d - delta_t) > 1e-5; delta_t += delta_t_d) {
		eps_machine min_EM = EM;
		bool successful_minimization = min_EM.minimize(l, delta_t);
		if (!successful_minimization) {
			cout << "Error: non deterministic minimization. From file:" << endl;
			cout << input_path << endl;
			cout << "Fatal error! Contact the creator!" << endl;
			exit(0);
		}
		dist << "Causal states: " << min_EM.get_number_of_states() << "\tdelta_t = " << fixed << setprecision(4) << delta_t << "\t\tD = " << setprecision(6) << distance(EM, min_EM) << endl;

	}
	dist.close();  
	//EM.make_DOT(output_path, 0, 1);
	//EM.make_GAP(output_path);
	//EM.print(output_path);
	//
	//string perm; int s1, s2;
	//cin >> perm >> s1 >> s2;
	//permutation_group_description(output_path, filename, s1, s2, perm, EM);
}




int main(int argc, char* argv[]) {

	srand(time(0));
	//debug.open("debug.txt");

	//command line parameters: default
	filesystem::directory_entry data_directory("z:\\GDM\\DATA\\Meditators_Data\\peak\\M03_R1_MW1_peak"); //input data directory
	int L = 5; //history length
	int l = 5; //length of future
	double delta_t = 0.305; //threshold delta
	string output_dir = filesystem::current_path().string();
	/*
	if (argc == 1) {
		cout << "Error: No data to process. The path to the directory with the input data must be specified.";
		exit(0);
	}
	string given_path(argv[1]); //path to the input data file
	data_directory = filesystem::directory_entry(given_path);
	if (!data_directory.exists()) {
		cout << "Error: Input data directory doesn't exist" << endl;
		exit(0);
	}
	
	for (int i = 2; i < argc; i++) {
		if (i == 2) {
			//cout << "param #" << i << ": " << argv[i] << endl;
			L = atoi(argv[i]);
			if (L <= 0) {
				cout << "Error: History length of pre-epsilon machine must be positive integer number" << endl;
				exit(0);
			}
		}
		else if (i == 3) {
			//cout << "param #" << i << ": " << argv[i] << endl;
			l = atoi(argv[i]);
			if (l <= 0) {
				cout << "Error: Length of future for epsilon machine minimization must be positive integer number" << endl;
				exit(0);
			}
		}
		else if (i == 4) {
			//cout << "param #" << i << ": " << argv[i] << endl;
			delta_t = atof(argv[i]);
			if (delta_t < 0 || delta_t > 1) {
				cout << "Error: Threshold delta for epsilon machine minimization must be real number in range [0..1]" << endl;
				exit(0);
			}
		}
		else if (i == 5) {
			string given_output_dir(argv[i]);
			if (!(filesystem::directory_entry(given_output_dir).exists())) {
				cout << "Error: The specified output directory does not exist." << endl;
				exit(0);
			}
			output_dir = given_output_dir;
		}
	}
	*/
	cout << "Processing started ..." << endl;

	my_path output_path(output_dir + "\\Output All Data");

	if (data_directory.is_directory()) {
		output_path.add(data_directory.path().filename().string());
		int cur_depth = 0;
		auto rec_dir_it = filesystem::recursive_directory_iterator(data_directory);
		for (auto& dirEntry : rec_dir_it)
		{
			while (rec_dir_it.depth() < cur_depth) {
				output_path.pop();
				cur_depth--;
			}
			if (dirEntry.is_directory()) {
				output_path.add(dirEntry.path().filename().string());
				cur_depth++;
			}
			else {
				//process_the_input_data_file(output_path.get(), dirEntry.path().string(), dirEntry.path().filename().string(), L, l, delta_t);
				minimization_series_at_different_deltas(output_path.get(), dirEntry.path().string(), dirEntry.path().filename().string(), L, l, 0, 0.5, 0.05);
			}
		}
	}
	else {
		//process_the_input_data_file(output_path.get(), data_directory.path().string(), data_directory.path().filename().string(), L, l, delta_t);
		minimization_series_at_different_deltas(output_path.get(), data_directory.path().string(), data_directory.path().filename().string(), L, l, 0, 0.5, 0.005);

	}
	cout << "Completed successfully!" << endl;
	//debug.close();
}


void eps_machine::resize() {
	state_word = vector<string>(number_of_states);
	transition = vector<vector<int>>(number_of_states, vector<int>(alphabet_size, 0));
	probability = vector<vector<double>>(number_of_states, vector<double>(alphabet_size, 0));

	number_of_occurrences_of_state = vector<int>(number_of_states, 0);
	number_of_occurrences_of_state_at_the_end_of_the_line = vector<int>(number_of_states, 0);
	number_of_occurrences_of_the_event_after_the_state = vector<vector<int>>(number_of_states, vector<int>(alphabet_size, 0));
}

// returns the number of the final state and the probability of this future
pair<int, double> eps_machine::p(int state, long long future, int cur_length_of_future) {
	if (cur_length_of_future == 0) return  { state, 1 };
	auto prev = p(state, future / alphabet_size, cur_length_of_future - 1);
	return { transition[prev.first][future % alphabet_size], prev.second * probability[prev.first][future % alphabet_size] };
}

bool eps_machine::check_direct_equivalence_of_states(int x, int y, bool checking_transition_probabilities, bool strict, bool only_for_maximum_length) {
	if (checking_transition_probabilities) return pairwise_transition_probabilities_comparison(x, y, length_of_future);
	else if (strict) return computational_strict_comparison(x, y, 1, 1, length_of_future, only_for_maximum_length);
	else return computational_non_strict_comparison(x, y, only_for_maximum_length);
};

bool eps_machine::pairwise_transition_probabilities_comparison(int x, int y, int cur_length_of_future, bool ok) {//over entire depth
	if (!ok) return false;//we already got mistake and don't need to check further
	if (cur_length_of_future < 1 || x == 0 || y == 0) return ok; //we have no future to check or further future is impossible
	for (int ev = 0; ev < alphabet_size && ok; ev++) { //look at the all branches down
		ok &= abs(probability[x][ev] - probability[y][ev]) < delta_t; //check probability of descend
		//go down and update the result considering the "sub tree"
		ok &= pairwise_transition_probabilities_comparison(transition[x][ev], transition[y][ev], cur_length_of_future - 1, ok);
	}
	return ok;
}

bool eps_machine::computational_strict_comparison(int x, int y, double px, double py, int cur_length_of_future, bool only_for_maximum_length, bool ok) {
	if (!ok) return false; //we already got mistake and don't need to check further
	if (cur_length_of_future < 1) return abs(px - py) < delta_t; //finish point, check the probabilities we came here with
	for (int ev = 0; ev < alphabet_size && ok; ev++) { //go down to reach finish point and update the result
		if (!only_for_maximum_length) ok &= abs(px - py) < delta_t; //check the probabilities we came here with
		//go down to update result with sub tree
		ok &= computational_strict_comparison(transition[x][ev], transition[y][ev], px * probability[x][ev], py * probability[y][ev], cur_length_of_future - 1, only_for_maximum_length, ok);
	}
	return ok;
};

bool eps_machine::computational_non_strict_comparison(int x, int y, bool only_for_maximum_length) {
	vector<double> sum_abs(length_of_future + 1, 0);
	calc_sum(x, y, 1, 1, length_of_future, sum_abs, only_for_maximum_length);
	for (int i = 0; i <= length_of_future; i++)
		if (sum_abs[i] >= delta_t) return false;
	return true;
};

void eps_machine::calc_sum(int x, int y, double px, double py, int cur_length_of_future, vector<double>& s, bool only_for_maximum_length) {
	if (cur_length_of_future < 0) { //finish point, add the difference of the probabilities we came here with
		s[cur_length_of_future] += abs(px - py);
		return;
	}
	for (int ev = 0; ev < alphabet_size; ev++) { //go down to reach finish point and update the result
		if (!only_for_maximum_length) s[cur_length_of_future] += abs(px - py);
		calc_sum(transition[x][ev], transition[y][ev], px * probability[x][ev], py * probability[y][ev], cur_length_of_future - 1, s, only_for_maximum_length);
	}
};

bool eps_machine::build(string nm, string filename, int L) {
	vector<string> input_data;
	ifstream fin; fin.open(filename);
	if (!fin.is_open()) return false;
	while (!fin.eof()) {
		string s; fin >> s;
		if (!s.empty()) input_data.push_back(s);
	}
	fin.close();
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
			if (input_data[i][j] < 'A' || input_data[i][j] > 'Z') return false;
			number_of_occurrences_of_letter_in_data[input_data[i][j] - 'A']++;
			alphabet_size = max(alphabet_size, input_data[i][j] - 'A' + 1);
		}
	}
	//DETERMINING STATES AND THEIR NUMBERS
	//firstly we put all states int the set "state_mask"
	//after it we give them numbers in lexicographical order
	//and remember this information in "state_num" set

	set<long long> state_mask;

	for (int i = 0; i < N; i++) {
		int n = input_data[i].length();
		if (input_data[i].size() < history_length) continue;
		//first state
		long long current_state = get_mask(input_data[i].substr(0, history_length));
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

	for (auto x = state_num.begin(); x != state_num.end(); ++x)
		state_word[x->second] = get_word(x->first);

	//COUNTING THE NUMBER OF OCCURRENCES OF STATES AND LETTERS AFTER THEM IN LINES
	for (int i = 0; i < N; i++) {
		int n = input_data[i].size();
		if (input_data[i].size() < history_length) continue;
		long long current_state = get_mask(input_data[i].substr(0, history_length));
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
	return true;
};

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
		if (new_state_word[new_num].empty())
			new_state_word[new_num] += get_word(state_mask);
		else
			new_state_word[new_num] += " " + get_word(state_mask);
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
						cout << "Error: different real transitions!" << endl;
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
				cout << "Error: non determined transition from equivalence class!" << endl;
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
					//cout << "eps dead: " << EPS->state_word[state] << endl; //output for debug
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

	DEAD = new_DEAD;
	return true;
}

void eps_machine::merge(disjoint_set_union& eq_classes, int x, int y, vector<vector<int>>& transition_from_class) {
	if (eq_classes.get(x) == eq_classes.get(y)) return;
	//debug << "merge: " << x << " and " << y << endl;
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

bool eps_machine::minimize(int l, double delta, bool checking_transition_probabilities, bool strict_comparison_condition, bool check_only_for_maximum_length) {
	length_of_future = l; delta_t = delta;
	int counter = 0;
	//debug << "step: " << counter << ", ";
	//debug << "partition size: " << number_of_states << endl;

	while (true) {
		//name.back() = '0' + counter;
		//print_for_debug(name + "_d" + to_string(delta) + "_step_" + to_string(counter) + ".txt");
		//debug.open(output_data_path + "Debug" + name + "_d" + to_string(delta) + "_step_" + to_string(counter) + ".txt");
		counter++;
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
					//debug << "! Directly_equivalent ! : " << i << " and " << j << endl;
					eq_classes.unite(i, j);
				}
			}
		}

		int k = eq_classes.get_partition_size();
		vector<vector<int>> pre_classes(k);
		auto num = eq_classes.get_renumbered_unions();
		for (int i = 0; i < number_of_states; i++) {
			pre_classes[num[eq_classes.get(i)]].push_back(i);
		}

		eq_classes.reset_data();

		for (int cur = 0; cur < k; cur++) {
			for (int i = 0; i < pre_classes[cur].size(); i++) {
				for (int j = i + 1; j < pre_classes[cur].size(); j++) {
					merge(eq_classes, pre_classes[cur][i], pre_classes[cur][j], transition_from_class);
				}
			}
		}

		if (eq_classes.get_partition_size() == number_of_states) break; // no pair of equivalent states
		//debug << "step: " << counter << ", "; 
		//debug << "partition size: " << eq_classes.get_partition_size() << endl;
		bool deterministic = define_minified_version(eq_classes, transition_from_class);
		if (!deterministic) { return false; }
		//debug.close();
	};
	return true;
};

void eps_machine::make_DOT(string output_path, bool labeled, bool without_impossible_state) {
	ofstream fout;
	fout.open(output_path + name + ".dot");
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

void eps_machine::make_GAP(string output_path) {
	ofstream fout;
	fout.open(output_path + name + ".g");
	//HEADER
	fout << "# Epsilon Machine Constructed from " << name << " with maximum history length " << history_length << " and future length " << length_of_future << "." << endl;
	fout << "#  with threshold delta for for causal state merging: " << delta_t << endl;
	fout << "#  unification criterion : step - by - step for each future length with all probabilities differing less than threshold delta." << endl;
	fout << "#" << endl;
	fout << "# GAP code generated by epsilon-machine-minimization by Hanna Derets and Chrystopher Nehaniv" << endl;
	fout << "# University of Waterloo Algebraic Intelligence Lab(2021)" << endl;
	fout << "#" << endl;
	fout << "# Transitions are Transformations t<i>  where <i> is member of the alphabet ABCD ." << endl;
	fout << "#  (These generate the transformation semigroup of the epsilon-machine.)" << endl;
	fout << "#" << endl;
	fout << "# Probabilities of transitions t<i> occurring are in state-indexed Lists p<i> where <i> is member of the alphabet ABCD ." << endl;
	fout << "#  (That is, the state j transition <i> occurs with probability given by the jth element of List p<i>.) " << endl;
	fout << "#" << endl;
	fout << "# Number of Causal States : " << number_of_states - 2 << " \"real\" states" << endl;
	fout << "#\t\t\t    +1 unreachable \"impossible\" state (state 1)" << endl;
	fout << "#\t\t\t    +1 the \"unknown\" state (state " << number_of_states << ")" << endl;
	fout << "#\t\t\t       for a total of " << number_of_states << " Causal states." << endl;
	fout << endl;

	fout << "number_of_causal_states := " << number_of_states << ";" << endl << endl;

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
			fout << setiosflags(ios::left) << setw(7) << fixed << setprecision(16) << probability[i][ev];
			if (i + 1 != number_of_states) fout << ", ";
		}
		fout << "];" << endl;
	}
	fout.close();
};

void eps_machine::print(string output_path) {
	ofstream fout;
	fout.open(output_path + name + ".txt");
	fout << "Alphabet size: " << alphabet_size << endl;
	fout << "History length: " << history_length << endl;
	fout << "Number of causal states: " << number_of_states << endl;
	fout << "Dead states: " << DEAD.size() << (DEAD.size() == 0 ? "" : ": ");
	for (auto x : DEAD) fout << state_word[x] << " ";
	fout << endl << endl;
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
		fout << i << ": \t\t";
		for (int ev = 0; ev < alphabet_size; ev++) {
			fout << transition[i][ev] << " \t";
		}
		fout << endl;
	}
	fout << "\nProbabilities \t";
	for (int ev = 0; ev < alphabet_size; ev++) {
		fout << char('A' + ev) << "\t";
	}
	fout << endl;
	for (int i = 0; i < number_of_states; i++) {
		fout << i << ": \t\t";
		for (int ev = 0; ev < alphabet_size; ev++) {
			fout << fixed << setprecision(2) << probability[i][ev] << " \t";
		}
		fout << endl;
	}
	fout.close();
};

void eps_machine::print_for_debug(string output_path, string filename) {

	ofstream fout;
	fout.open(output_path + filename + ".txt");
	fout << number_of_states << " " << state_num.size() << endl;
	for (auto cur = state_num.begin(); cur != state_num.end(); ++cur) {
		fout << cur->first << " " << cur->second << endl;
	}
	for (int i = 0; i < number_of_states; i++) {
		for (int ev = 0; ev < alphabet_size; ev++) {
			fout << transition[i][ev] << " ";
		}
		fout << endl;
	}
	for (int i = 0; i < number_of_states; i++) {
		for (int ev = 0; ev < alphabet_size; ev++) {
			fout << fixed << setprecision(16) << probability[i][ev] << " ";
		}
		fout << endl;
	}
	fout.close();
	/*
	ofstream fout;
	fout.open(output_data_path + filename + ".txt");
	fout << "Alphabet size: " << alphabet_size << endl;
	fout << "History length: " << history_length << endl;
	fout << "Number of causal states: " << number_of_states << endl;
	fout << "Dead states: " << DEAD.size() << (DEAD.size() == 0 ? "" : ": ");
	for (auto x : DEAD) fout << state_word[x] << " ";
	fout << endl << endl;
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
		fout << i << ": \t\t";
		for (int ev = 0; ev < alphabet_size; ev++) {
			fout << transition[i][ev] << " \t";
		}
		fout << endl;
	}
	fout << "\nProbabilities \t";
	for (int ev = 0; ev < alphabet_size; ev++) {
		fout << char('A' + ev) << "\t";
	}
	fout << endl;
	for (int i = 0; i < number_of_states; i++) {
		fout << i << ": \t\t";
		for (int ev = 0; ev < alphabet_size; ev++) {
			fout << fixed << setprecision(2) << probability[i][ev] << " \t";
		}
		fout << endl;
	}
	fout.close();
	*/
};

void eps_machine::print_dead() {
	if (DEAD.empty()) {
		cout << "No DEAD states!" << endl;
		return;
	}
	cout << "DEAD states: " << endl;
	for (auto x : DEAD) cout << x << " " << state_word[x] << endl;
};

double distance(eps_machine EPS1, eps_machine EPS2) {
	if (EPS1.get_alphabet_size() != EPS2.get_alphabet_size() || EPS1.get_history_length() != EPS2.get_history_length())
		return -1;
	double d = 0;
	for (long long mask = 0; mask < binpow(EPS1.get_alphabet_size(), EPS1.get_history_length()); mask++) {
		for (int event = 0; event < EPS1.get_alphabet_size(); event++) {
			int n1 = EPS1.get_number_of_state(mask);
			int n2 = EPS2.get_number_of_state(mask);
			double p1 = (n1 == -1 ? 0 : EPS1.get_probability(n1, event));
			double p2 = (n2 == -1 ? 0 : EPS2.get_probability(n2, event));
			d += abs(p1 - p2);
		}
	}
	d /= binpow(EPS1.get_alphabet_size(), EPS1.get_history_length());
	return d;
};

void dist_series(string output_path, eps_machine PEM, double delta_t_start, double delta_t_finish, double dt, int length_of_future) {
	ofstream dist;
	dist.open(output_path + PEM.get_name() + ".txt");

	for (double delta_t = delta_t_start; delta_t <= delta_t_finish; delta_t += dt) {
		//cout << delta_t << endl;
		eps_machine EM = PEM; EM.minimize(length_of_future, delta_t);
		dist << "Causal states: " << EM.get_number_of_states() << "\tdelta_t = " << fixed << setprecision(4) << delta_t << "\t\tD = " << setprecision(6) << distance(PEM, EM) << endl;
	}
	dist.close();
}

/*

 void permutation_group_description(string output_path, string filename, int s1, int s2, string perm, eps_machine EM) {
	ofstream fout; fout.open(output_path + filename + "_PermGroupDesc.txt");
	vector<vector<int>> st(EM.get_number_of_states());
	for (auto x = EM.state_num.begin(); x != EM.state_num.end(); ++x) {
		st[x->second].push_back(x->first);
	}
	fout << "Transitions with word: " << perm << endl;
	int cur_st = s1; fout << s1 << " -> ";
	for (int i = 0; i < perm.size(); i++) {
		cur_st = EM.transition[cur_st][perm[i] - 'A'];
		fout << cur_st; if (i + 1 != perm.size()) fout << " -> ";
	}
	fout << endl;
	fout << "Transitions with word: " << perm << endl;
	cur_st = s2; fout << s2 << " -> ";
	for (int i = 0; i < perm.size(); i++) {
		cur_st = EM.transition[cur_st][perm[i] - 'A'];
		fout << cur_st; if (i + 1 != perm.size()) fout << " -> ";
	}
	fout << endl;
	fout << "FROM " << s1 << " TO " << s2 << ":" << endl;
	int cur_state = s1;
	string cur_perm = perm;
	while (!cur_perm.empty()) {
		string max_future;
		set<int> max_f_start, max_f_finish;
		fout << "Current class : [" << cur_state << "]" << endl;
		fout << "members: ";
		for (auto class_member : st[cur_state]) {
			fout << EM.get_word(class_member) << " ";
			int next_state = class_member;
			string cur_future;
			for (int i = 0; i < cur_perm.length(); i++) {
				if (EM.transition[next_state][cur_perm[i] - 'A'] != 0 && EM.transition[next_state][cur_perm[i] - 'A'] != EM.number_of_states - 1) {
					next_state = EM.transition[next_state][cur_perm[i] - 'A'];
					cur_future += cur_perm[i];
				}
				else break;
			}
			if (cur_future.length() > max_future.length()) {
				max_future = cur_future;
				max_f_start.clear(); max_f_finish.clear();
				max_f_start.insert(class_member);
				max_f_finish.insert(next_state);
			}
			else if (cur_future.length() == max_future.length()) {
				max_f_start.insert(class_member);
				max_f_finish.insert(next_state);
			}
		}
		fout << endl;
		fout << "The maximum future that exists for class members: " << max_future << endl;
		fout << " for members: "; for (auto x : max_f_start) fout << EM.get_word(x) << " "; fout << endl;
		fout << "leads to members: "; for (auto x : max_f_finish) fout << EM.get_word(x) << " "; fout << endl;
		fout << "of class number " << EM.get_number_of_state(*max_f_finish.begin()) << endl << endl;
		cur_state = EM.get_number_of_state(*max_f_finish.begin());
		cur_perm = cur_perm.substr(max_future.size());
	}
	///////////////////////
	fout << "FROM " << s2 << " TO " << s1 << ":" << endl;
	cur_state = s2;
	cur_perm = perm;
	while (!cur_perm.empty()) {
		string max_future;
		set<int> max_f_start, max_f_finish;
		fout << "Current class : [" << cur_state << "]" << endl;
		fout << "members: ";
		for (auto class_member : st[cur_state]) {
			fout << EM.get_word(class_member) << " ";
			int next_state = class_member;
			string cur_future;
			for (int i = 0; i < cur_perm.length(); i++) {
				if (EM.transition[next_state][cur_perm[i] - 'A'] != 0 && EM.transition[next_state][cur_perm[i] - 'A'] != EM.number_of_states - 1) {
					next_state = EM.transition[next_state][cur_perm[i] - 'A'];
					cur_future += cur_perm[i];
				}
				else break;
			}
			if (cur_future.length() > max_future.length()) {
				max_future = cur_future;
				max_f_start.clear(); max_f_finish.clear();
				max_f_start.insert(class_member);
				max_f_finish.insert(next_state);
			}
			else if (cur_future.length() == max_future.length()) {
				max_f_start.insert(class_member);
				max_f_finish.insert(next_state);
			}
		}
		fout << endl;
		fout << "The maximum future that exists for class members: " << max_future << endl;
		fout << " for members: "; for (auto x : max_f_start) fout << EM.get_word(x) << " "; fout << endl;
		fout << "leads to members: "; for (auto x : max_f_finish) fout << EM.get_word(x) << " "; fout << endl;
		fout << "of class number " << EM.get_number_of_state(*max_f_finish.begin()) << endl << endl;
		cur_state = EM.get_number_of_state(*max_f_finish.begin());
		cur_perm = cur_perm.substr(max_future.size());
	}
	fout.close();
}

void run_fileset_for_minimization(vector<string>& file_name, string mode, int L) {
	ofstream FL;
	FL.open(output_data_path + "FileList_" + mode + ".txt");
	FL << "filelist := [";
	bool first_FL = true;
	vector<vector<string>> data(file_name.size());
	//read data
	for (int i = 0; i < file_name.size(); i++) {
		ifstream fin; fin.open(input_data_path + file_name[i] + ".txt");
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
		for (double delta = 0; abs(0.5 - delta) > 1e-5; delta += 0.05) {
			string eps_name = PRE[i].get_name() + "_l" + to_string(L) + "_d" + to_string(delta).substr(2, 2);
			MIN[i] = PRE[i]; MIN[i].change_name(eps_name);
			MIN[i].minimize(L, delta);
			MIN[i].make_GAP();
			MIN[i].print();
			MIN[i].make_DOT(0, 1);
			FL << (!first_FL ? "," : "") << "\"" << eps_name + ".g\"";
			first_FL = false;
		}
	}
	FL << "];";
	FL.close();
}

void run_file_for_minimization(string file_name, int L_start, int L_finish, double d_start, double d_finish, double d_step) {
	vector<string> data;
	ifstream fin; fin.open(input_data_path + file_name + ".txt");
	while (!fin.eof()) {
		string s; fin >> s;
		if (!s.empty()) data.push_back(s);
	}
	fin.close();

	ofstream flist; flist.open(output_data_path + "FileList.txt");
	flist << "filelist := ["; bool first = true;
	for (int L = L_start; L <= L_finish; L++) {
		//cout << L << endl;
		eps_machine PRE;
		PRE.build(file_name + "_L" + to_string(L), data, L);
		for (double delta_t = d_start; abs(d_finish - delta_t) > 1e-5; delta_t += d_step) {
			eps_machine EM = PRE;
			string new_name = PRE.get_name() + "_l" + to_string(L) + "_d" + to_string(delta_t).substr(2, 3);
			flist << (first ? "" : ", ") << "\"" << new_name + ".g\"";
			first = false;
			EM.change_name(new_name);
			EM.minimize(L, delta_t);
			EM.make_GAP();
			EM.make_DOT(0, 1);
			EM.print();
		}
	}
	flist << "];";
	flist.close();
}

*/


