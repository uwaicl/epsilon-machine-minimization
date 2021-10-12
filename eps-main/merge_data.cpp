#include "std_lib.hpp"

void merge_data_into_one_file(filesystem::path input_dir_path, filesystem::path output_dir_path, string pattern, string res_filename, filesystem::path filelist_output_path, set<string> exclude) {

	ofstream filelist; filelist.open(filelist_output_path.string() + "\\" + "ListOfMergedFiles_" + res_filename + ".txt");
	ofstream fout; fout.open(output_dir_path.string() + "\\" + res_filename);
	auto rec_dir_it = filesystem::recursive_directory_iterator(input_dir_path);
	for (auto& dirEntry : rec_dir_it)
	{
		if (!dirEntry.is_directory()) {
			string cur_filename = dirEntry.path().filename().string();
			bool ok = true;
			for (int i = 0; i < pattern.size() && ok; i++) {
				if (pattern[i] != '?' && pattern[i] != cur_filename[i]) ok = false;
			}
			for (auto it = exclude.begin(); it != exclude.end(); ++it) {
				string sbstr = *it;
				for (int i = 0; i + sbstr.size() <= cur_filename.size() && ok; i++) {
					bool included = true;
					for (int j = 0; i < sbstr.size(); j++)
						if (cur_filename[i + j] != sbstr[j]) included = false;
					if (included) ok = false;
				}
			}
			if (!ok) continue;
			filelist << cur_filename << endl;
			ifstream fin; fin.open(dirEntry.path().string());
			while (!fin.eof()) {
				string s; fin >> s;
				if (!s.empty()) fout << s << endl;
			}
			fin.close();
		}
	}
	fout.close(); filelist.close();
}
