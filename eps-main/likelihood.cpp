#include "std_lib.hpp"
#include "directory_path.hpp"
#include "set_of_eps_machines.hpp"
#include "epsilon_machine.hpp"

pair<pair<int, int>, double> eps_machine::get_line_log_likelihood(string s) {
	if (s.size() < history_length) return make_pair(make_pair(s.size(), 0), log2(0));
	int restart_1 = 0;//can't find state
	int restart_2 = 0;//zero probability transition
	while (get_number_of_state(s.substr(restart_1, history_length)) == -1 && restart_1 + history_length + 1 < s.size())
		restart_1++;
	int state = get_number_of_state(s.substr(restart_1, history_length));
	if (state == -1) return make_pair(make_pair(s.size(), 0), log2(0));

	double log_p = log2(1.0 * number_of_occurrences_of_state[state] / total_number_of_occurrences_of_states);
	for (int i = restart_1 + history_length; i < s.size(); i++) {
		if (transition[state][s[i] - 'A'] != 0) {
			log_p += log2(probability[state][s[i] - 'A']);
			state = transition[state][s[i] - 'A'];
		}
		else {
			if (get_number_of_state(s.substr(i - history_length + 1, history_length)) == -1) //non-occurring state
				while (get_number_of_state(s.substr(i - history_length + 1, history_length)) == -1 && i + 1 < s.size()) {
					restart_1++; i++;
				}
			else restart_2++; //zero-probability transition to existing state
			state = get_number_of_state(s.substr(i - history_length + 1, history_length));
		}
	}
	return make_pair(make_pair(restart_1, restart_2), log_p);
}
pair<pair<int, int>, pair<double, double>> eps_machine::get_file_log_likelihood(vector<string> &input_file) {
	int r1 = 0, r2 = 0, length = 0;
	double av_lk = 0, cum_lk = 0;
	bool min_inf = false;
	for (int i = 0; i < input_file.size(); i++) {
		length += input_file[i].size();
		auto cur_line = get_line_log_likelihood(input_file[i]);
		r1 += cur_line.first.first, r2 += cur_line.first.second;
		if (cur_line.second == log2(0)) {
			min_inf = true; cum_lk = log2(0);
		}
		if(!min_inf) cum_lk += cur_line.second;
	}
	if(min_inf) av_lk = log2(0);
	else av_lk = cum_lk / (length - (r1 + r2));
	return make_pair(make_pair(r1, r2), make_pair(av_lk, cum_lk));
};

struct eps_log_lk_for_file {
	int restart1 = 0, restart2 = 0, restart3 = 0;
	double average_log_likelihood = 0, cumulative_log_likelihood = 0;
	string eps_name;
	eps_log_lk_for_file(int r1, int r2, int r3, double av, double cum, string name) {
		restart1 = r1;
		restart2 = r2;
		restart3 = r3;
		average_log_likelihood = av;
		cumulative_log_likelihood = cum;
		eps_name = name;
	}
	bool operator<(eps_log_lk_for_file x) const {
		if (restart1 + restart2 == x.restart1 + x.restart2) {
			if (abs(cumulative_log_likelihood - x.cumulative_log_likelihood) < 1e-9) {
				return eps_name < x.eps_name;
			}
			return cumulative_log_likelihood > x.cumulative_log_likelihood;
		}
		return restart1 + restart2 < x.restart1 + x.restart2;
	}
};

double log2_of_the_min_nonzero_transition_probability(set_of_machines eps_set) {
	auto eps = eps_set.get_eps();
	double res = 2;
	for (int i = 0; i < eps.size(); i++) {
		for (int ev = 0; ev < eps[i].get_alphabet_size(); ev++) {
			for (int state = 0; state < eps[i].get_number_of_states(); state++) {
				if (eps[i].get_transition(state, ev) != 0)
					res = min(res, eps[i].get_probability(state, ev));
			}
		}
	}
	return log2(res);
};

bool is_substring(string sub, string word) {
	for (int i = 0; i < word.size(); i++) {
		bool ok = true;
		for (int j = 0; j < sub.size(); j++) {
			if (i + j >= word.size() || word[i + j] != sub[j]) {
				ok = false;
				break;
			}
		}
		if (ok) return true;
	}
	return false;
}

vector<double> mind_mode_matching_measures(string seq_file_name, vector<pair<double, string>> cum_log_eps_name) {
	string seq_mind_mode = "?";
	for (string mode : {"MW", "Ver", "Vis"}) {
		if(is_substring(mode, seq_file_name))
			seq_mind_mode = mode;
	}
	vector<string> eps_mind_modes;
	for (int i = 0; i < cum_log_eps_name.size(); i++) {
		string cur_eps_mode = "?";
		for (string mode : {"MW", "Ver", "Vis"}) {
			if (is_substring(mode, cum_log_eps_name[i].second))
				cur_eps_mode = mode;
		}
		eps_mind_modes.push_back(cur_eps_mode);
	}
	double top1 = (eps_mind_modes[0] == seq_mind_mode) ? 100 : 0;
	double top3 = ((eps_mind_modes[0] == seq_mind_mode) ? 100 : 0) + ((eps_mind_modes[1] == seq_mind_mode) ? 50 : 0) + ((eps_mind_modes[2] == seq_mind_mode) ? 33 : 0);
	top3 *= 100.0 / 183.0;
	int score = 0, num_of_matches = 0, num_all = cum_log_eps_name.size();
	for (int i = 0; i < num_all; i++) {
		if (eps_mind_modes[i] == seq_mind_mode) {
			num_of_matches++;
			score += i + 1;
		}
	}
	int score_min = (1 + num_of_matches) * num_of_matches / 2, score_max = (2 * num_all - num_of_matches + 1) * num_of_matches / 2;
	double rank = 100.0*(score_max - score) / (score_max - score_min);
	return { top1,top3,rank };
};
pair<int,int> success_top1_match_for_key(vector<pair<string, int>> seq_top1score, string key) {
	int num_elements = 0, num_matches = 0;
	for (int i = 0; i < seq_top1score.size(); i++) {
		if (is_substring(key, seq_top1score[i].first)) {
			num_elements++;
			num_matches += (seq_top1score[i].second == 100);
		}
	}
	return make_pair(num_matches, num_elements);
}
vector<double> person_matching_measures(string seq_file_name, vector<pair<double, string>> cum_log_eps_name) {
	
	string seq_person = "?";
	for (int i = 1; i <= 26; i++) {
		string num = to_string(i); if(num.size() < 2) num = '0' + num;
		if (is_substring("C" + num, seq_file_name))
			seq_person = "C" + num;
	}
	vector<string> eps_persons;
	for (int i = 0; i < cum_log_eps_name.size(); i++) {
		string cur_eps_mode = "?";
		for (int i = 1; i <= 26; i++) {
			string num = to_string(i); if (num.size() < 2) num = '0' + num;
			if (is_substring("C" + num, cum_log_eps_name[i].second))
				cur_eps_mode = "C" + num;
		}
		eps_persons.push_back(cur_eps_mode);
	}
	double top1 = (eps_persons[0] == seq_person) ? 100 : 0;
	double top3 = ((eps_persons[0] == seq_person) ? 100 : 0) + ((eps_persons[1] == seq_person) ? 50 : 0) + ((eps_persons[2] == seq_person) ? 33 : 0);
	top3 *= 100.0 / 183.0;
	int score = 0, num_of_matches = 0, num_all = cum_log_eps_name.size();
	for (int i = 0; i < num_all; i++) {
		if (eps_persons[i] == seq_person){
			num_of_matches++;
			score += i + 1;
		}
	}
	int score_min = (1 + num_of_matches) * num_of_matches / 2, score_max = (2 * num_all - num_of_matches + 1) * num_of_matches / 2;
	double rank = 100.0 * (score_max - score) / (score_max - score_min);
	return { top1,top3,rank };
};

void likelihood(set_of_machines eps_set, filesystem::path sequences_path, filesystem::path output_path, string eps_set_name, string string_set_name, bool lk_csv, bool lk_json, bool lk_seq_json, bool lk_rank_penalized, string matching_by) {
	my_path output_dir(output_path.string() + subdir + "Likelihood");
	string filename = "EPS_" + eps_set_name + "_L" + to_string(eps_set.get_history_length()), d_short;
	if (eps_set.is_minimized())
	{
		d_short = (abs(eps_set.get_delta() - 1) > 0.0001 ? to_string(eps_set.get_delta()).substr(2, 3) : "1e0");
		filename += "_l" + to_string(eps_set.get_length_of_future()) + "_d" + d_short + "_" + eps_set.get_short_eq_condition();
	}
	filename += "_SEQ_" + string_set_name;
	auto eps = eps_set.get_eps();

	ofstream fout_csv, fout_json, fout_json_seq, fout_rank;
	if (lk_csv) fout_csv.open(output_dir.get() + filename + "_likelihood.csv");
	if (lk_json) fout_json.open(output_dir.get() + filename + "_likelihood.json");
	if (lk_seq_json)fout_json_seq.open(output_dir.get() + filename + "_likelihood_seq.json");
	if (lk_rank_penalized)fout_rank.open(output_dir.get() + filename + "_rank_penalized.csv");


	fout_csv << "# the likelihood that the sequences of microstates from the \"" << sequences_path.string() << "\" directory correspond to " << endl;
	fout_csv << "# " << eps_set.get_detail_info() << endl;
	fout_csv << "# the output data is divided into groups by files with sequences of observations. the epsilon machines are ordered in decreasing likelihood. information about restarts is attached for each sequence:" << endl;
	fout_csv << "# restart of type 1 - caused by the absence of a state in the epsilon machine - non-occurring substring" << endl;
	fout_csv << "# restart of type 2 - caused by an impossible transition from the state of the machine" << endl;
	fout_csv << "# restart of type 3 - caused by a break in the sequence of observations(a new line in the input file)" << endl;
	fout_csv << "#% " << eps_set.get_short_name() << endl << endl;


	//rank
	fout_rank << "# Top1 Top3 and Rank measures of mind-mode prediction based on the likelihood that" << endl;
	fout_rank << "# the sequences of microstates from the \"" << sequences_path.string() << "\" directory correspond to the epsilon machine from " << endl;
	fout_rank << "# " << eps_set.get_detail_info() << endl;
	fout_rank << "# three types of restarts may occur while calculation and likelihood of the sequence matching machine is penalized by restarts of types 1 and 2:" << endl;
	fout_rank << "# restart of type 1 - caused by the absence of a state in the epsilon machine - non-occurring substring (penalized)" << endl;
	fout_rank << "# restart of type 2 - caused by an impossible transition from the state of the machine (penalized)" << endl;
	fout_rank << "# restart of type 3 - caused by a break in the sequence of observations(a new line in the input file) (not penalized)" << endl;
	fout_rank << "# The penalty is defined as the logarithm of the smallest possible non-zero transition probability in all the machines against which this sequence is tested " << endl;
	fout_rank << "# divided by the base of the logarithm used(2).The resulting value can also be interpreted as twice as ‘bad’ as the least likely existing transition." << endl;
	fout_rank << "#% " << eps_set.get_short_name() << endl << endl;

	fout_rank << "#File with sequences,Top1,Top3,Rank" << endl << endl;
	//rank

	double penalty = 0;
	if (lk_rank_penalized) penalty = log2_of_the_min_nonzero_transition_probability(eps_set);

	//for latex table in USAFOSR we need to take average, so we have to remember info about all sequences in one array and select with a key
	vector<pair<string, int>>  seq_top1score;
	//

	//vector<json> J_list;
	//vector<json> J_seq_list;
	auto rec_dir_it = filesystem::recursive_directory_iterator(filesystem::directory_entry(sequences_path));
	for (auto& dirEntry : rec_dir_it) {
		if (!dirEntry.is_directory()) {
			string cur_seq_file = dirEntry.path().stem().string();
			vector<string> input_file;
			ifstream fin; fin.open(dirEntry.path());
			while (!fin.eof()) {
				string sequence; fin >> sequence;
				if (sequence.empty()) continue;
				input_file.push_back(sequence);
			}
			fin.close();
			int line_cnt = input_file.size();
			vector<eps_log_lk_for_file> res;
			vector<pair<double, string>> cum_log_eps_name;

			for (int i = 0; i < eps.size(); i++) {
				auto lk = eps[i].get_file_log_likelihood(input_file);
				res.push_back({ lk.first.first, lk.first.second, line_cnt - 1, lk.second.first, lk.second.second, eps[i].get_name() });
				cum_log_eps_name.push_back(make_pair(res.back().cumulative_log_likelihood, res.back().eps_name));
			}
			sort(res.begin(), res.end());

			sort(cum_log_eps_name.begin(), cum_log_eps_name.end());
			reverse(cum_log_eps_name.begin(), cum_log_eps_name.end());

			vector<double> matching_measures;
			if (matching_by == "mind_mode")
				matching_measures = mind_mode_matching_measures(cur_seq_file, cum_log_eps_name);
			else if (matching_by == "person")
				matching_measures = person_matching_measures(cur_seq_file, cum_log_eps_name);

			fout_rank << cur_seq_file << "," << matching_measures[0] << "," << matching_measures[1] << "," << matching_measures[2] << endl;

			seq_top1score.push_back({ cur_seq_file , matching_measures[0] });

			fout_csv << "Likelihood for file " << cur_seq_file << " : " << endl << endl;
			fout_csv << "Epsilon machine,RestartType1,RestartType2,RestartType3,CumulativeLogLikelihood,AverageLogLikelihood" << endl;


			for (int i = 0; i < res.size(); i++) {

				fout_csv << i + 1 << "." << res[i].eps_name << "," << res[i].restart1 << "," << res[i].restart2 << "," << res[i].restart3 << ",";
				fout_csv << fixed << setprecision(16) << res[i].cumulative_log_likelihood << "," << setprecision(16) << res[i].average_log_likelihood << endl;


				json cur_obj, cur_seq_obj;
				cur_obj["machine"] = cur_seq_obj["machine"] = res[i].eps_name + ".dot";
				cur_obj["sequence_name"] = cur_seq_obj["sequence_name"] = cur_seq_file;
				string sequence;
				if (lk_seq_json) {
					for (auto cur_line : input_file) {
						sequence += "*" + cur_line;
					}
				}
				cur_seq_obj["sequence"] = sequence;

				cur_obj["cumulative_log_likelihood"] = cur_seq_obj["cumulative_log_likelihood"] = res[i].cumulative_log_likelihood;
				cur_obj["average_log_likelihood"] = cur_seq_obj["average_log_likelihood"] = res[i].average_log_likelihood;


				cur_obj["restart1"] = cur_seq_obj["restart1"] = res[i].restart1;
				cur_obj["restart2"] = cur_seq_obj["restart2"] = res[i].restart2;
				cur_obj["restart3"] = cur_seq_obj["restart3"] = res[i].restart3;
				//J_list.push_back(cur_obj);
				//J_seq_list.push_back(cur_seq_obj);
			}

			fout_csv << endl << endl;
		}
	}


	//fout_json << J_list << endl;
	//fout_json_seq << J_seq_list << endl;

	if (matching_by == "mind_mode") {
		//num of matches for mind modes
		ofstream fout_matches_with_key, fout_matches_with_key_num;
		fout_matches_with_key.open(output_dir.get() + string_set_name + "_matches_with_key.txt", ios::app);
		fout_matches_with_key_num.open(output_dir.get() + string_set_name + "_num_of_matches_with_key.txt", ios::app);
		auto res1 = success_top1_match_for_key(seq_top1score, "MW");
		double av1 = res1.first * 100.0 / res1.second, st_dev1 = sqrt((res1.first * (100 - av1) * (100 - av1) + av1 * av1 * (res1.second - res1.first)) / res1.second);

		auto res2 = success_top1_match_for_key(seq_top1score, "Ver");
		double av2 = res2.first * 100.0 / res2.second, st_dev2 = sqrt((res2.first * (100 - av2) * (100 - av2) + av2 * av2 * (res2.second - res2.first)) / res2.second);

		auto res3 = success_top1_match_for_key(seq_top1score, "Vis");
		double av3 = res3.first * 100.0 / res3.second, st_dev3 = sqrt((res3.first * (100 - av3) * (100 - av3) + av3 * av3 * (res3.second - res3.first)) / res3.second);

		string time_mode_of_seq = "?";
		for (auto md : { "clock", "peak", "event" }) {
			if (is_substring(md, sequences_path.string())) {
				time_mode_of_seq = md;
			}
		}

		fout_matches_with_key << "time = \"" << time_mode_of_seq << "\";" << endl;
		fout_matches_with_key << "history = \"" << eps_set.get_history_length() << "\";" << endl;

		fout_matches_with_key << "MW & " << av1 << " , $\\sigma$ = " << st_dev1 << endl;
		fout_matches_with_key << "Ver & " << av2 << " , $\\sigma$ = " << st_dev2 << endl;
		fout_matches_with_key << "Vis & " << av3 << " , $\\sigma$ = " << st_dev3 << endl;


		fout_matches_with_key_num << "time = \"" << time_mode_of_seq << "\";" << endl;
		fout_matches_with_key_num << "history = \"" << eps_set.get_history_length() << "\";" << endl;

		fout_matches_with_key_num << "MW & " << res1.first << " & " << res1.second << endl;
		fout_matches_with_key_num << "Ver & " << res2.first << " & " << res2.second << endl;
		fout_matches_with_key_num << "Vis & " << res3.first << " & " << res3.second << endl;

		fout_matches_with_key << endl << endl;

	}
	else {
		//num of matches for persons
		ofstream fout_matches_with_key, fout_matches_with_key_num;
		fout_matches_with_key.open(output_dir.get() + string_set_name + "_matches_with_key.txt", ios::app);
		fout_matches_with_key_num.open(output_dir.get() + string_set_name + "_num_of_matches_with_key.txt", ios::app);

		string time_mode_of_seq = "?";
		for (auto md : { "clock", "peak", "event" }) {
			if (is_substring(md, sequences_path.string())) {
				time_mode_of_seq = md;
			}
		}
		fout_matches_with_key << "time = \"" << time_mode_of_seq << "\";" << endl;
		fout_matches_with_key << "history = \"" << eps_set.get_history_length() << "\";" << endl;


		fout_matches_with_key_num << "time = \"" << time_mode_of_seq << "\";" << endl;
		fout_matches_with_key_num << "history = \"" << eps_set.get_history_length() << "\";" << endl;

		for (int i = 1; i <= 26; i++) {
			if (i == 21) continue;
			string key = to_string(i); if (key.size() < 2) key = '0' + key;
			key = "C" + key;

			auto res1 = success_top1_match_for_key(seq_top1score, key);
			double av1 = res1.first * 100.0 / res1.second, st_dev1 = sqrt((res1.first * (100 - av1) * (100 - av1) + av1 * av1 * (res1.second - res1.first)) / res1.second);

			fout_matches_with_key << key << " & " << av1 << " , $\\sigma$ = " << st_dev1 << endl;
			fout_matches_with_key_num << key << " & " << res1.first << " & " << res1.second << endl;
		}

		
		fout_matches_with_key << endl << endl;

	}

	fout_csv.close();
	fout_json.close();
	fout_json_seq.close();
}