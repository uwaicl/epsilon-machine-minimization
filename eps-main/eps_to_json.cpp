#include "std_lib.hpp"
#include "epsilon_machine.hpp"


void to_json(json& j, const eps_machine& eps) {
	j = json{
		{"epsilon_machine_name", eps.name},
		{"observation_sequence_file", eps.observation_sequence_file},
		{"input_alphabet_size", eps.alphabet_size},
		{"number_of_causal_states", eps.number_of_states},
		{"mode", eps.mode},
		{"epsilon_machine_is_minimized", eps.minimized},
		{"length_of_the_history_on_which_the_automaton_is_built", eps.history_length},
		{"maximum_length_of_equiprobable_futures_for_equivalent_states", eps.length_of_future},
		{"method_of_checking_two_states_of_the_machine_for_equivalence", eps.equivalence_condition},
		{"method_of_checking_two_states_of_the_machine_for_equivalence_(short_name)", eps.short_eq_condition},
		{"total_number_of_occurrences_of_states_in_the_input_file", eps.total_number_of_occurrences_of_states},
		{"total_number_of_letters_in_the_input_file", eps.total_number_of_letters},
		{"threshold_delta_of_the_difference_between_equivalent_states", eps.delta_t },
		{"observation_interval_in_seconds", eps.observation_interval},
		{"matrix_of_probabilities_of_occurrence_of_events_in_the_states_of_the_epsilon automaton", eps.probability},
		{"transition_matrix_after_the_occurrence_of_events_in_the_states_of_the_epsilon_automaton", eps.transition},
		{"words_corresponding_to_the_causal_states", eps.state_word},
		{"pairs_(word_mask, number_of_the_causal_state_to_which_it_belongs)", eps.state_num},
		{"number_of_occurrences_of_the_causal_states", eps.number_of_occurrences_of_state},
		{"number_of_occurrences_of_the_causal_states_at_the_end_of_the_line_in_the_input_file", eps.number_of_occurrences_of_state_at_the_end_of_the_line},
		{"number_of_occurrences_of_the_events_after_the_causal_states", eps.number_of_occurrences_of_the_event_after_the_state},
		{"number_of_occurrences_of_letters_in_the_input_file", eps.number_of_occurrences_of_letter_in_data},
		{"dead_states", eps.dead_states},
		{"zzz_completed_description_zzz", true},
	};
}

void from_json(const json& j, eps_machine& eps) {
	j.at("epsilon_machine_name").get_to(eps.name);
	j.at("epsilon_machine_name").get_to(eps.name);
    j.at("observation_sequence_file").get_to(eps.observation_sequence_file);
	j.at("input_alphabet_size").get_to(eps.alphabet_size);
	j.at("number_of_causal_states").get_to(eps.number_of_states);
	j.at("mode").get_to(eps.mode);
	j.at("epsilon_machine_is_minimized").get_to(eps.minimized);
	j.at("length_of_the_history_on_which_the_automaton_is_built").get_to(eps.history_length);
	j.at("maximum_length_of_equiprobable_futures_for_equivalent_states").get_to(eps.length_of_future);
	j.at("method_of_checking_two_states_of_the_machine_for_equivalence").get_to(eps.equivalence_condition);
	j.at("method_of_checking_two_states_of_the_machine_for_equivalence_(short_name)").get_to(eps.short_eq_condition);
	j.at("total_number_of_occurrences_of_states_in_the_input_file").get_to(eps.total_number_of_occurrences_of_states);
	j.at("total_number_of_letters_in_the_input_file").get_to(eps.total_number_of_letters);
	j.at("threshold_delta_of_the_difference_between_equivalent_states").get_to(eps.delta_t);
	j.at("observation_interval_in_seconds").get_to(eps.observation_interval);
	j.at("matrix_of_probabilities_of_occurrence_of_events_in_the_states_of_the_epsilon automaton").get_to(eps.probability);
	j.at("transition_matrix_after_the_occurrence_of_events_in_the_states_of_the_epsilon_automaton").get_to(eps.transition);
	j.at("words_corresponding_to_the_causal_states").get_to(eps.state_word);
	j.at("pairs_(word_mask, number_of_the_causal_state_to_which_it_belongs)").get_to(eps.state_num);
	j.at("number_of_occurrences_of_the_causal_states").get_to(eps.number_of_occurrences_of_state);
	j.at("number_of_occurrences_of_the_causal_states_at_the_end_of_the_line_in_the_input_file").get_to(eps.number_of_occurrences_of_state_at_the_end_of_the_line);
	j.at("number_of_occurrences_of_the_events_after_the_causal_states").get_to(eps.number_of_occurrences_of_the_event_after_the_state);
	j.at("number_of_occurrences_of_letters_in_the_input_file").get_to(eps.number_of_occurrences_of_letter_in_data);
	j.at("dead_states").get_to(eps.dead_states);
}