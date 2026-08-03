//Runtime call profiler for the instrumented HERCULES build target.
//This file is deliberately compiled without -finstrument-functions.

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <cxxabi.h>
#include <dlfcn.h>
#include <fstream>
#include <iomanip>
#include <string>
#include <unordered_map>
#include <vector>

namespace {

using Clock=std::chrono::steady_clock;

struct function_stats {
  std::uint64_t calls=0;
  std::uint64_t inclusive_ns=0;
  std::uint64_t exclusive_ns=0;
};

struct call_frame {
  void* function=nullptr;
  Clock::time_point start;
  std::uint64_t child_ns=0;
};

struct profile_state {
  std::unordered_map<void*,function_stats> stats;
  std::vector<call_frame> frames;
  Clock::time_point first_entry;
  Clock::time_point last_exit;
  bool have_measurement=false;
};

//The state intentionally remains allocated until process exit so that the
//reporting destructor can safely use it after other static destructors run.
profile_state& get_profile_state()
{
  static profile_state* state=new profile_state();
  return *state;
}

std::uint64_t elapsed_ns(const Clock::time_point& start,
                         const Clock::time_point& end)
{
  return static_cast<std::uint64_t>(
    std::chrono::duration_cast<std::chrono::nanoseconds>(end-start).count());
}

std::string function_name(void* address)
{
  Dl_info symbol_info;
  if ((dladdr(address,&symbol_info)==0)||(symbol_info.dli_sname==nullptr)){
    return "<unknown>";
  }

  int status=0;
  char* demangled=abi::__cxa_demangle(symbol_info.dli_sname,nullptr,nullptr,&status);
  std::string name=(status==0 && demangled!=nullptr) ? demangled : symbol_info.dli_sname;
  std::free(demangled);
  return name;
}

void write_report()
{
  profile_state& state=get_profile_state();
  std::string report_path="/tmp/hercules_profile.txt";
  const char* requested_path=std::getenv("HERCULES_PROFILE_REPORT");
  if (requested_path!=nullptr && requested_path[0]!='\0'){
    report_path=requested_path;
  }

  struct report_row {
    std::string name;
    function_stats stats;
  };
  std::vector<report_row> rows;
  rows.reserve(state.stats.size());
  for (const auto& entry:state.stats){
    rows.push_back({function_name(entry.first),entry.second});
  }
  std::sort(rows.begin(),rows.end(),[](const report_row& left,
                                      const report_row& right){
    return left.stats.exclusive_ns>right.stats.exclusive_ns;
  });

  std::uint64_t total_exclusive_ns=0;
  for (const report_row& row:rows){
    total_exclusive_ns+=row.stats.exclusive_ns;
  }
  std::uint64_t wall_ns=0;
  if (state.have_measurement){
    wall_ns=elapsed_ns(state.first_entry,state.last_exit);
  }

  std::ofstream report(report_path);
  report << "# HERCULES instrumented function profile\n";
  report << "# Profile wall time (s): " << static_cast<double>(wall_ns)/1.0E9 << "\n";
  report << "# Sum of exclusive time (s): "
         << static_cast<double>(total_exclusive_ns)/1.0E9 << "\n";
  report << "# Function calls inclusive_s exclusive_s function\n";
  report << std::setprecision(8) << std::fixed;
  for (const report_row& row:rows){
    report << row.stats.calls << " "
           << static_cast<double>(row.stats.inclusive_ns)/1.0E9 << " "
           << static_cast<double>(row.stats.exclusive_ns)/1.0E9 << " "
           << row.name << "\n";
  }
}

struct profile_report_writer {
  ~profile_report_writer()
  {
    write_report();
  }
};

profile_report_writer report_writer;

} //namespace

extern "C" {

void __cyg_profile_func_enter(void* function,void*)
  __attribute__((no_instrument_function));
void __cyg_profile_func_exit(void* function,void*)
  __attribute__((no_instrument_function));

void __cyg_profile_func_enter(void* function,void*)
{
  profile_state& state=get_profile_state();
  const Clock::time_point now=Clock::now();
  if (!state.have_measurement){
    state.first_entry=now;
    state.have_measurement=true;
  }
  ++state.stats[function].calls;
  state.frames.push_back({function,now,0});
}

void __cyg_profile_func_exit(void* function,void*)
{
  profile_state& state=get_profile_state();
  if (state.frames.empty()){
    return;
  }

  call_frame frame=state.frames.back();
  if (frame.function!=function){
    return;
  }
  state.frames.pop_back();

  const Clock::time_point now=Clock::now();
  const std::uint64_t inclusive_ns=elapsed_ns(frame.start,now);
  function_stats& stats=state.stats[function];
  stats.inclusive_ns+=inclusive_ns;
  stats.exclusive_ns+=inclusive_ns-frame.child_ns;
  if (!state.frames.empty()){
    state.frames.back().child_ns+=inclusive_ns;
  }
  state.last_exit=now;
}

} //extern "C"
