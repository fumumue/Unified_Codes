#include "common.h"
#include <stdio.h>
#include <string.h>

static void usage(const char *prog) {
  printf("Usage: %s [--engine unified|hu] [--family ag|classical] [options]\n", prog);
  puts("  --engine unified   Use unified_codes implementation (default)");
  puts("  --engine hu        Use moffet_hu_complete_integrated implementation");
  puts("  --family ag        Select AG-code commands (default)");
  puts("  --family classical Select classical-code commands");
  puts("  --help             Show this overview");
  puts("  --help-all         Show help for both families in selected engine");
}

int main(int argc, char **argv) {
  enum { ENGINE_UNIFIED, ENGINE_HU } engine = ENGINE_UNIFIED;
  enum { FAMILY_AUTO, FAMILY_AG, FAMILY_CLASSICAL } family = FAMILY_AUTO;
  int family_was_explicit = 0;
  char *args[argc + 1];
  int nargc = 1;
  args[0] = argv[0];

  for (int i = 1; i < argc; ++i) {
    if (!strcmp(argv[i], "--engine")) {
      if (i + 1 >= argc) {
        fprintf(stderr, "--engine requires unified or hu\n");
        return 2;
      }
      const char *v = argv[++i];
      if (!strcmp(v, "unified") || !strcmp(v, "a")) engine = ENGINE_UNIFIED;
      else if (!strcmp(v, "hu") || !strcmp(v, "b")) engine = ENGINE_HU;
      else {
        fprintf(stderr, "unknown engine '%s' (use unified or hu)\n", v);
        return 2;
      }
      continue;
    }
    if (!strcmp(argv[i], "--engine=unified") || !strcmp(argv[i], "--engine=a")) {
      engine = ENGINE_UNIFIED;
      continue;
    }
    if (!strcmp(argv[i], "--engine=hu") || !strcmp(argv[i], "--engine=b")) {
      engine = ENGINE_HU;
      continue;
    }
    if (!strcmp(argv[i], "--family")) {
      if (i + 1 >= argc) {
        fprintf(stderr, "--family requires ag or classical\n");
        return 2;
      }
      const char *v = argv[++i];
      family_was_explicit = 1;
      if (!strcmp(v, "ag")) family = FAMILY_AG;
      else if (!strcmp(v, "classical") || !strcmp(v, "classic")) family = FAMILY_CLASSICAL;
      else {
        fprintf(stderr, "unknown family '%s' (use ag or classical)\n", v);
        return 2;
      }
      continue;
    }
    if (!strncmp(argv[i], "--family=", 9)) {
      const char *v = argv[i] + 9;
      family_was_explicit = 1;
      if (!strcmp(v, "ag")) family = FAMILY_AG;
      else if (!strcmp(v, "classical") || !strcmp(v, "classic")) family = FAMILY_CLASSICAL;
      else {
        fprintf(stderr, "unknown family '%s' (use ag or classical)\n", v);
        return 2;
      }
      continue;
    }
    args[nargc++] = argv[i];
  }
  args[nargc] = NULL;

  if (nargc == 1 || (nargc == 2 && !strcmp(args[1], "--help") && !family_was_explicit)) {
    usage(argv[0]);
    return 0;
  }

  if (family == FAMILY_AUTO) {
    for (int i = 1; i < nargc; ++i)
      if (!strcmp(args[i], "--code") || !strcmp(args[i], "--mode")) {
        family = FAMILY_CLASSICAL;
        break;
      }
    if (family == FAMILY_AUTO) family = FAMILY_AG;
  }

  if (nargc == 2 && !strcmp(args[1], "--help-all")) {
    char *help_argv[] = { args[0], "--help", NULL };
    int a, b;
    if (engine == ENGINE_UNIFIED) {
      a = uc_ag_run(2, help_argv);
      b = uc_classical_run(2, help_argv);
    } else {
      a = hu_ag_run(2, help_argv);
      b = hu_classical_run(2, help_argv);
    }
    return a ? a : b;
  }

  if (engine == ENGINE_UNIFIED)
    return family == FAMILY_CLASSICAL ? uc_classical_run(nargc, args)
                                      : uc_ag_run(nargc, args);
  return family == FAMILY_CLASSICAL ? hu_classical_run(nargc, args)
                                    : hu_ag_run(nargc, args);
}
