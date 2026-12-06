#include "timer.h"

uint64_t tsc_get_freq_hz_(unsigned rem_den[static restrict 2])
{
  rem_den[0u] = 0u;
  rem_den[1u] = 0u;
  return UINT64_C(1000000000);
}

int64_t get_thread_ns_()
{
  struct timespec t;
  return (clock_gettime(CLOCK_THREAD_CPUTIME_ID, &t) ? INT64_C(-1) : t2ns(&t));
}

int64_t get_sys_us_()
{
  struct timeval t;
  return (gettimeofday(&t, NULL) ? INT64_C(-1) : t2us(&t));
}
