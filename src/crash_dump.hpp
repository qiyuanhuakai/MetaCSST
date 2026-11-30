#ifndef CRASH_DUMP_HPP
#define CRASH_DUMP_HPP

#ifdef _WIN32

#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#include <dbghelp.h>

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <string>

namespace metacsst::app {

inline std::wstring windows_dump_path;
inline std::string windows_dump_path_utf8;

inline LONG WINAPI write_windows_minidump(EXCEPTION_POINTERS* exception_pointers) {
  HANDLE dump_file = CreateFileW(
      windows_dump_path.c_str(), GENERIC_WRITE, FILE_SHARE_READ, nullptr,
      CREATE_ALWAYS, FILE_ATTRIBUTE_NORMAL, nullptr);
  if (dump_file == INVALID_HANDLE_VALUE) {
    std::fprintf(stderr, "MetaCSST: failed to create crash dump file.\n");
    return EXCEPTION_CONTINUE_SEARCH;
  }

  MINIDUMP_EXCEPTION_INFORMATION exception_information{};
  exception_information.ThreadId = GetCurrentThreadId();
  exception_information.ExceptionPointers = exception_pointers;
  exception_information.ClientPointers = FALSE;

  const auto dump_type = static_cast<MINIDUMP_TYPE>(
      MiniDumpWithIndirectlyReferencedMemory | MiniDumpScanMemory |
      MiniDumpWithThreadInfo);
  const BOOL written = MiniDumpWriteDump(
      GetCurrentProcess(), GetCurrentProcessId(), dump_file, dump_type,
      exception_pointers ? &exception_information : nullptr, nullptr, nullptr);
  const DWORD dump_error = written ? ERROR_SUCCESS : GetLastError();
  CloseHandle(dump_file);

  if (written) {
    std::fprintf(stderr, "MetaCSST: crash dump written to %s\n",
                 windows_dump_path_utf8.c_str());
  } else {
    std::fprintf(stderr, "MetaCSST: MiniDumpWriteDump failed with error %lu.\n",
                 dump_error);
  }
  return EXCEPTION_CONTINUE_SEARCH;
}

inline void initialize_crash_dumps(const char* executable_path) {
  namespace fs = std::filesystem;
  try {
    fs::path directory = fs::current_path();
    if (const char* configured_directory = std::getenv("METACSST_DUMP_DIR")) {
      directory = configured_directory;
      std::error_code error;
      fs::create_directories(directory, error);
      if (error) {
        directory = fs::current_path();
      }
    }

    const std::string program = fs::path(executable_path).stem().string();
    const auto timestamp = std::chrono::system_clock::to_time_t(
        std::chrono::system_clock::now());
    const fs::path dump_path = directory /
        (program + "-" + std::to_string(GetCurrentProcessId()) + "-" +
         std::to_string(timestamp) + ".dmp");
    windows_dump_path = dump_path.wstring();
    windows_dump_path_utf8 = dump_path.string();
  } catch (...) {
    windows_dump_path = L"MetaCSST-crash.dmp";
    windows_dump_path_utf8 = "MetaCSST-crash.dmp";
  }
  SetUnhandledExceptionFilter(write_windows_minidump);
}

}  // namespace metacsst::app

#else

#include <sys/resource.h>

namespace metacsst::app {

inline void initialize_crash_dumps(const char*) {
  rlimit limits{};
  if (getrlimit(RLIMIT_CORE, &limits) != 0) {
    return;
  }
  if (limits.rlim_cur == limits.rlim_max) {
    return;
  }
  limits.rlim_cur = limits.rlim_max;
  setrlimit(RLIMIT_CORE, &limits);
}

}  // namespace metacsst::app

#endif

#endif
