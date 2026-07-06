#pragma once

#include <string>

void install_signal_handler();
void schedule_internal_timeout(int seconds);
[[noreturn]] void force_external_timeout();
void publish_best_output(std::string output);
void set_publish_enabled(bool enabled);
