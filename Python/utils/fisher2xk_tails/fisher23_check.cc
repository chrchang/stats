// Reads "tag m11 m12 m13 m21 m22 m23" lines and prints
//   tag m11 m12 m13 m21 m22 m23 lnp lnpmid
// from Fisher23P() and Fisher2xkP() with logp set (%a hex floats; four
// columns: Fisher23P lnp, lnpmid, then Fisher2xkP lnp, lnpmid).
#include <cstdio>

#include "fisher.h"

int main() {
  char tag[256];
  int obs[6];
  while (scanf("%255s %d %d %d %d %d %d", tag, &obs[0], &obs[1], &obs[2], &obs[3], &obs[4], &obs[5]) == 7) {
    printf("%s %d %d %d %d %d %d", tag, obs[0], obs[1], obs[2], obs[3], obs[4], obs[5]);
    for (int midp = 0; midp != 2; ++midp) {
      printf(" %a", plink2::Fisher23P(obs[0], obs[1], obs[2], obs[3], obs[4], obs[5], midp, 1));
    }
    for (int midp = 0; midp != 2; ++midp) {
      printf(" %a", plink2::Fisher2xkP(obs, 3, midp, 1, -1e300));
    }
    printf("\n");
    fflush(stdout);
  }
  return 0;
}
