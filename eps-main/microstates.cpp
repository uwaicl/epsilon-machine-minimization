#include "std_lib.hpp"
#include "directory_path.hpp"
#include "set_of_eps_machines.hpp"
#include "epsilon_machine.hpp"

void microstate_characteristic(filesystem::path input_path, filesystem::path output_path, double observation_interval, string res_filename)
{
	my_path output_dir(output_path.string() + subdir + "MicrostatesCharacteristic");
	
	vector<string> filename;
	vector<vector<string>> sequences;
	int alphabet_size = 0;
	map<char, int> microstates;
	//cout << "microstates:" << endl;
	//cout << "start reading" << endl;
	auto rec_dir_it = filesystem::recursive_directory_iterator(input_path);
	for (auto& dirEntry : rec_dir_it)
	{
		if (!dirEntry.is_directory()) {
			filename.push_back(dirEntry.path().stem().string());
			vector<string> cur_seq;
			ifstream fin; fin.open(dirEntry.path());
			while (!fin.eof()) {
				string cur; fin >> cur;
				if (!cur.empty()) {
					cur_seq.push_back(cur);
					for (auto x : cur) microstates[x] = 0;
				}
			}
			fin.close();
			sequences.push_back(cur_seq);
			//cout << "finish reading of the " << dirEntry.path().stem().string() << endl;
		}
	}
	//alphabet_size = microstates.size();
	for (auto it = microstates.begin(); it != microstates.end(); ++it) {
		it->second = alphabet_size;
		alphabet_size++;
	}
	int n = filename.size();

	vector<vector<double>> average_duration(n, vector<double> (alphabet_size, 0)), frequency_of_occurrence_per_second(n, vector<double>(alphabet_size, 0)), coverage(n, vector<double>(alphabet_size, 0));
	vector<vector<double>> st_dev_av_dur_local(n, vector<double>(alphabet_size, 0));
	vector<double> av_dur_global(alphabet_size, 0), av_freq_global(alphabet_size, 0), av_coverage_global(alphabet_size, 0);
	vector<double> st_dev_av_dur_global(alphabet_size, 0), st_dev_freq_global(alphabet_size, 0), st_dev_coverage_global(alphabet_size, 0);


	for (int file_ind = 0; file_ind < n; file_ind++) {
		//cout << "start process " << filename[file_ind] << endl;
		vector<int> number_of_event_intervals(alphabet_size, 0);
		vector<int> number_of_letter_in_the_intervals(alphabet_size, 0);
		int total_number_of_letters_in_the_intervals = 0;
		for (int i = 0; i < sequences[file_ind].size(); i++) {
			int left = 0, right = sequences[file_ind][i].size() - 1;
			while (left < sequences[file_ind][i].size() && sequences[file_ind][i][left] == sequences[file_ind][i][0]) left++;
			while (right > 0 && sequences[file_ind][i][right] == sequences[file_ind][i][sequences[file_ind][i].size() - 1]) right--;

			for (int j = left; j <= right; j++) {
				number_of_letter_in_the_intervals[microstates[sequences[file_ind][i][j]]]++;
				total_number_of_letters_in_the_intervals++;
				if (sequences[file_ind][i][j] != sequences[file_ind][i][j - 1]) number_of_event_intervals[microstates[sequences[file_ind][i][j]]]++;
			}
		}
		for (int j = 0; j < alphabet_size; j++) {
			average_duration[file_ind][j] = observation_interval * number_of_letter_in_the_intervals[j] / number_of_event_intervals[j];
			frequency_of_occurrence_per_second[file_ind][j] = 1.0 * number_of_event_intervals[j] / (total_number_of_letters_in_the_intervals * observation_interval);
			coverage[file_ind][j] = 1.0 * number_of_letter_in_the_intervals[j] / total_number_of_letters_in_the_intervals;
			
			av_dur_global[j] += average_duration[file_ind][j];
			av_freq_global[j] += frequency_of_occurrence_per_second[file_ind][j];
			av_coverage_global[j] += coverage[file_ind][j];
		}
		//standart deviation
		for (int i = 0; i < sequences[file_ind].size(); i++) {
			int left = 0, right = sequences[file_ind][i].size() - 1;
			while (left < sequences[file_ind][i].size() && sequences[file_ind][i][left] == sequences[file_ind][i][0]) left++;
			while (right > 0 && sequences[file_ind][i][right] == sequences[file_ind][i][sequences[file_ind][i].size() - 1]) right--;

			int duration_of_the_event_interval = 0;
			for (int j = left; j <= right; j++) {
				duration_of_the_event_interval++;
				if (sequences[file_ind][i][j + 1] != sequences[file_ind][i][j]) {
					int event = microstates[sequences[file_ind][i][j]];
					st_dev_av_dur_local[file_ind][event] += (average_duration[file_ind][event] - observation_interval * duration_of_the_event_interval) * (average_duration[file_ind][event] - observation_interval * duration_of_the_event_interval);
					duration_of_the_event_interval = 0;
				}
			}
		}
		for (int event = 0; event < alphabet_size; event++) {
			st_dev_av_dur_local[file_ind][event] /= number_of_event_intervals[event];
			st_dev_av_dur_local[file_ind][event] = sqrt(st_dev_av_dur_local[file_ind][event]);
		}
		//cout << "finish process " << filename[file_ind] << endl;

		//////////////////////////////////////////
	}
	for (int ev = 0; ev < alphabet_size; ev++) {
		av_dur_global[ev] /= n;
		av_freq_global[ev] /= n;
		av_coverage_global[ev] /= n;
	}
	for (int file_ind = 0; file_ind < n; file_ind++) {
		for (int ev = 0; ev < alphabet_size; ev++) {
			st_dev_av_dur_global[ev] += (average_duration[file_ind][ev] - av_dur_global[ev]) * (average_duration[file_ind][ev] - av_dur_global[ev]);
			st_dev_freq_global[ev] += (frequency_of_occurrence_per_second[file_ind][ev] - av_freq_global[ev]) * (frequency_of_occurrence_per_second[file_ind][ev] - av_freq_global[ev]);
			st_dev_coverage_global[ev] += (coverage[file_ind][ev] - av_coverage_global[ev]) * (coverage[file_ind][ev] - av_coverage_global[ev]);
		}
	}
	for (int ev = 0; ev < alphabet_size; ev++) {
		st_dev_av_dur_global[ev] /= n; st_dev_av_dur_global[ev] = sqrt(st_dev_av_dur_global[ev]);
		st_dev_freq_global[ev] /= n; st_dev_freq_global[ev] = sqrt(st_dev_freq_global[ev]);
		st_dev_coverage_global[ev] /= n; st_dev_coverage_global[ev] = sqrt(st_dev_coverage_global[ev]);
	}
	ofstream fout; fout.open(output_dir.get() + res_filename + "_microst_charact.csv");
	//cout << "start print" << endl;
	fout << "# characteristic of microstates in sequences of observations from a directory: " << input_path.string() << endl;
	fout << "# observations were recorded with an interval of " << observation_interval << " seconds" << endl;

	//table header
	fout << "LOCAL" << endl;
	
	for (auto x: microstates) {
		fout << ",AverageDur" << x.first;
	}
	fout << ",";

	for (auto x : microstates) {
		fout << ",FreqPerSec" << x.first;
	}
	fout << ",";

	for (auto x : microstates) {
		fout << ",Coverage" << x.first;
	}
	fout << ",";

	for (auto x : microstates) {
		fout << ",StDevAvDurLocal" << x.first;
	}
	

	fout << endl;
	for (int i = 0; i < n; i++) {
		fout << filename[i];
		for (int j = 0; j < alphabet_size; j++) {
			fout << "," << setprecision(16) << average_duration[i][j];
		}
		fout << ",";

		for (int j = 0; j < alphabet_size; j++) {
			fout << "," << setprecision(16) << frequency_of_occurrence_per_second[i][j];
		}
		fout << ",";

		for (int j = 0; j < alphabet_size; j++) {
			fout << "," << setprecision(16) << coverage[i][j];
		}
		fout << ",";

		for (int j = 0; j < alphabet_size; j++) {
			fout << "," << setprecision(16) << st_dev_av_dur_local[i][j];
		}
		fout << endl;
	}
	fout << endl;
	fout << "GLOBAL" << endl;
	for (auto x : microstates) {
		fout << ",StDevAvDurGlobal" << x.first;
	}
	fout << ",";
	for (auto x : microstates) {
		fout << ",StDevFreqGlobal" << x.first;
	}
	fout << ",";
	for (auto x : microstates) {
		fout << ",StDevCoverageGlobal" << x.first;
	}
	fout << endl;

	for (int j = 0; j < alphabet_size; j++) {
		fout << "," << setprecision(16) << st_dev_av_dur_global[j];
	}
	fout << ",";

	for (int j = 0; j < alphabet_size; j++) {
		fout << "," << setprecision(16) << st_dev_freq_global[j];
	}
	fout << ",";

	for (int j = 0; j < alphabet_size; j++) {
		fout << "," << setprecision(16) << st_dev_coverage_global[j];
	}
	//cout << "finish print" << endl;

}