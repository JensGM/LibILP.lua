/*
** Operation counts for a cost model of the game's interpreter (LibILP build agent).
** Counts, while enabled by __count(true): every VM instruction by opcode and by
** function prototype, every call by callee (Lua prototype or C closure) and by
** caller prototype, tables and Lua closures made, bytes allocated.
** __countdump(path) writes them as text. Also a native `bit` library with the
** semantics of tests/bit51.lua (unsigned results, arshift signed), so that bit
** operations count as C calls, as in the game.
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define lcount_c
#define LUA_CORE
#include "lua.h"
#include "lauxlib.h"
#include "lobject.h"
#include "lstate.h"
#include "lopcodes.h"
#include "lcount.h"

int lc_on = 0;
unsigned long long lc_tables = 0, lc_lclosures = 0, lc_bytes = 0;

#define HSIZE (1 << 16)
typedef struct { const void *key; LcFn fn; } Slot;
static Slot *slots = NULL;

LcFn *lc_fn (const void *key) {
  unsigned h;
  if (!slots) slots = (Slot *)calloc(HSIZE, sizeof(Slot));
  h = (unsigned)(((size_t)key >> 4) * 2654435761u) & (HSIZE - 1);
  while (slots[h].key && slots[h].key != key) h = (h + 1) & (HSIZE - 1);
  if (!slots[h].key) { slots[h].key = key; }
  return &slots[h].fn;
}

/* calls per call site: (prototype, line) of the caller */
typedef struct { const void *p; int line; unsigned long long lua, c; } Site;
#define SSIZE (1 << 18)
static Site *sites = NULL;
void lc_site (const void *p, int line, int isC) {
  unsigned h;
  if (!sites) sites = (Site *)calloc(SSIZE, sizeof(Site));
  h = (unsigned)((((size_t)p >> 4) * 2654435761u) ^ ((unsigned)line * 40503u)) & (SSIZE - 1);
  while (sites[h].p && (sites[h].p != p || sites[h].line != line)) h = (h + 1) & (SSIZE - 1);
  if (!sites[h].p) { sites[h].p = p; sites[h].line = line; }
  if (isC) sites[h].c++; else sites[h].lua++;
}

static int l_count (lua_State *L) {
  lc_on = lua_toboolean(L, 1);
  return 0;
}

static int l_reset (lua_State *L) {
  (void)L;
  if (slots) memset(slots, 0, HSIZE * sizeof(Slot));
  if (sites) memset(sites, 0, SSIZE * sizeof(Site));
  lc_tables = lc_lclosures = lc_bytes = 0;
  return 0;
}

static int l_dump (lua_State *L) {
  const char *path = luaL_checkstring(L, 1);
  FILE *f = fopen(path, "w");
  int i, o;
  if (!f) return luaL_error(L, "cannot open %s", path);
  fprintf(f, "TOT tables %llu lclosures %llu bytes %llu\n", lc_tables, lc_lclosures, lc_bytes);
  fprintf(f, "OPS");
  for (o = 0; o < NUM_OPCODES; o++) fprintf(f, " %s", luaP_opnames[o]);
  fprintf(f, "\n");
  for (i = 0; slots && i < HSIZE; i++) {
    Slot *s = &slots[i];
    if (!s->key) continue;
    if (s->fn.isC) {
      fprintf(f, "C function: %p %llu\n", s->key, s->fn.entries);
    } else {
      const Proto *p = (const Proto *)s->key;
      fprintf(f, "L %s:%d %llu %llu %llu", getstr(p->source), p->linedefined, s->fn.entries, s->fn.callsLua, s->fn.callsC);
      for (o = 0; o < NUM_OPCODES; o++) fprintf(f, " %llu", s->fn.ops[o]);
      fprintf(f, "\n");
    }
  }
  for (i = 0; sites && i < SSIZE; i++) {
    Site *s = &sites[i];
    if (!s->p) continue;
    fprintf(f, "S %s:%d %llu %llu\n", getstr(((const Proto *)s->p)->source), s->line, s->lua, s->c);
  }
  fclose(f);
  return 0;
}

/* bit, after tests/bit51.lua */
#define P32 4294967296.0
static double lc_mod (double a, double b) { return a - floor(a / b) * b; }
static unsigned int norm (double x) { return (unsigned int)lc_mod(floor(x), P32); }
typedef unsigned int (*Op2) (unsigned int, unsigned int);
static unsigned int op_and (unsigned int a, unsigned int b) { return a & b; }
static unsigned int op_or (unsigned int a, unsigned int b) { return a | b; }
static unsigned int op_xor (unsigned int a, unsigned int b) { return a ^ b; }
static int fold (lua_State *L, Op2 op) {
  int n = lua_gettop(L), i;
  unsigned int r = norm(luaL_checknumber(L, 1));
  for (i = 2; i <= n; i++) r = op(r, norm(luaL_checknumber(L, i)));
  lua_pushnumber(L, (lua_Number)r);
  return 1;
}
static int b_and (lua_State *L) { return fold(L, op_and); }
static int b_or (lua_State *L) { return fold(L, op_or); }
static int b_xor (lua_State *L) { return fold(L, op_xor); }
static int b_not (lua_State *L) { lua_pushnumber(L, 4294967295.0 - norm(luaL_checknumber(L, 1))); return 1; }
static int b_lshift (lua_State *L) {
  double a = norm(luaL_checknumber(L, 1)), n = lc_mod(luaL_checknumber(L, 2), 32);
  lua_pushnumber(L, lc_mod(a * pow(2, n), P32)); return 1;
}
static int b_rshift (lua_State *L) {
  double a = norm(luaL_checknumber(L, 1)), n = lc_mod(luaL_checknumber(L, 2), 32);
  lua_pushnumber(L, floor(a / pow(2, n))); return 1;
}
static int b_arshift (lua_State *L) {
  double n = lc_mod(luaL_checknumber(L, 2), 32);
  double a = norm(luaL_checknumber(L, 1));
  double r = floor(a / pow(2, n));
  if (a >= 2147483648.0) r = r + (P32 - pow(2, 32 - n));
  if (r >= 2147483648.0) r = r - P32;
  lua_pushnumber(L, r); return 1;
}
static const luaL_Reg bitfuncs[] = {
  {"band", b_and}, {"bor", b_or}, {"bxor", b_xor}, {"bnot", b_not},
  {"lshift", b_lshift}, {"rshift", b_rshift}, {"arshift", b_arshift}, {NULL, NULL}
};

LUALIB_API int luaopen_count (lua_State *L) {
  lua_register(L, "__count", l_count);
  lua_register(L, "__countreset", l_reset);
  lua_register(L, "__countdump", l_dump);
  luaL_register(L, "bit", bitfuncs);
  return 1;
}
