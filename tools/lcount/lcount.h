#ifndef lcount_h
#define lcount_h
#include "lua.h"
#include "lopcodes.h"
typedef struct LcFn {
  unsigned long long entries, callsLua, callsC;
  unsigned long long ops[NUM_OPCODES];
  int isC;
} LcFn;
extern int lc_on;
extern unsigned long long lc_tables, lc_lclosures, lc_bytes;
LcFn *lc_fn (const void *key);
void lc_site (const void *p, int line, int isC);
int luaopen_count (lua_State *L);
#endif
