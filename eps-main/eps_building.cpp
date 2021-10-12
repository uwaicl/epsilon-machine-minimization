#include "std_lib.hpp"
#include "epsilon_machine.hpp"

bool eps_machine::build(string nm, filesystem::path input_file, int L, string initial_mode) {
	vector<string> input_data;
	ifstream fin; fin.open(input_file);
	if (!fin.is_open()) return false;
	while (!fin.eof()) {
		string s; fin >> s;
		if (!s.empty()) input_data.push_back(s);
	}
	fin.close();
	name = nm;
	observation_sequence_file = input_file.string();
	minimized = false;
	history_length = L;
	length_of_future = delta_t = -1;
	int N = input_data.size();
	mode = initial_mode;
	//determining the length of the alphabet and counting the number of letters
	total_number_of_occurrences_of_states = total_number_of_letters = alphabet_size = 0;
	number_of_occurrences_of_letter_in_data = vector<int>(27, 0);
	for (int i = 0; i < N; i++) {
		int n = input_data[i].length();
		total_number_of_occurrences_of_states += n - history_length + 1;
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
					dead_states.insert(state);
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
