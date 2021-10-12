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

void likelihood(set_of_machines eps_set, filesystem::path sequences_path, filesystem::path output_path, string eps_set_name, string string_set_name, bool lk_csv, bool lk_json, bool lk_seq_json) {
	my_path output_dir(output_path.string() + subdir + "Likelihood");
	string filename = "EPS_" + eps_set_name + "_L" + to_string(eps_set.get_history_length());
	if (eps_set.is_minimized())
		filename += "_l" + to_string(eps_set.get_length_of_future()) + "_d" + to_string(eps_set.get_delta()).substr(2, 3) + "_" + eps_set.get_short_eq_condition();
	filename += "_SEQ_" + string_set_name;
	auto eps = eps_set.get_eps();

	ofstream fout_csv, fout_json, fout_json_seq;
	if (lk_csv) fout_csv.open(output_dir.get() + filename + "_likelihood.csv");
	if (lk_json) fout_json.open(output_dir.get() + filename + "_likelihood.json");
	if (lk_seq_json)fout_json_seq.open(output_dir.get() + filename + "_likelihood_seq.json");


	fout_csv << "# the likelihood that the sequences of microstates from the \"" << sequences_path.stem().string() << "\" directory correspond to " << endl;
	fout_csv << "# " << eps_set.get_detail_info() << endl;
	fout_csv << "# the output data is divided into groups by files with sequences of observations. the epsilon machines are ordered in decreasing likelihood. information about restarts is attached for each sequence:" << endl;
	fout_csv << "# restart of type 1 - caused by the absence of a state in the epsilon machine - non-occurring substring" << endl;
	fout_csv << "# restart of type 2 - caused by an impossible transition from the state of the machine" << endl;
	fout_csv << "# restart of type 3 - caused by a break in the sequence of observations(a new line in the input file)" << endl;
	fout_csv << "#% " << eps_set.get_short_name() << endl << endl;

	vector<json> J_list;
	vector<json> J_seq_list;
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
			for (int i = 0; i < eps.size(); i++) {
				auto lk = eps[i].get_file_log_likelihood(input_file);
				res.push_back({ lk.first.first, lk.first.second, line_cnt - 1, lk.second.first, lk.second.second, eps[i].get_name() });
			}
			sort(res.begin(), res.end());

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
				J_list.push_back(cur_obj);
				J_seq_list.push_back(cur_seq_obj);
			}

			fout_csv << endl << endl;
		}
	}
	fout_json << J_list << endl;
	fout_json_seq << J_seq_list << endl;

	fout_csv.close();
	fout_json.close();
	fout_json_seq.close();
}