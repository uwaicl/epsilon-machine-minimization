#include "std_lib.hpp"
#include "epsilon_machine.hpp"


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
