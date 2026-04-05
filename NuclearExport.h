#pragma once
// DLL export macro (static library — no-op)
#ifdef _WIN32
  #ifdef NUCLEARPHYSICS_EXPORTS
    #define NUC_API __declspec(dllexport)
  #else
    #define NUC_API
  #endif
#else
  #define NUC_API
#endif
