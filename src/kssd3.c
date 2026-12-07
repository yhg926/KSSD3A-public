#include "global_wrapper.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "global_basic.h"
#include "build_version.h"
  /** Global Options **/
const char *argp_program_version = "KSSD3A " KSSD_VERSION " (source " KSSD_SOURCE_COMMIT "; " KSSD_SOURCE_STATUS "; checkout " KSSD_CHECKOUT_STATUS ")";
const char *argp_program_bug_address = "yhg926@gmail.com";
//argp_err_exit_status = 1;

extern int kssd_snp_command(int argc, char **argv);
int kssd_snp_forward_reads;

int main(int argc, char** argv)
{
  if (argc > 2 && !strcmp(argv[1], "--internal-snp-stream") && !strcmp(argv[2], "sketch")) {
    kssd_snp_forward_reads = 1;
    memmove(argv+1, argv+2, (size_t)(argc-1)*sizeof(*argv));
    --argc;
  }
  if (argc > 2) {
    const char *flag = !strcmp(argv[1], "ani") ? "--estimate-snps" :
                       !strcmp(argv[1], "sketch") ? "--snp-evidence" : NULL;
    for (int i = 2; flag && i < argc; ++i) {
      if (!strcmp(argv[i], "--")) break;
      if (!strcmp(argv[i],flag) || (!strcmp(argv[1],"sketch") &&
          (!strcmp(argv[i],"--snp-quick") || !strcmp(argv[i],"--snp-cache")))) return kssd_snp_command(argc, argv);
    }
  }
	
  setvbuf(stdout, (char *)NULL, _IOLBF, 0);
  setvbuf(stderr, (char *)NULL, _IOLBF, 0);
  // initial domain and long domain(with subcommand)
	const char subcommand_n[] = "<subcommand>";
  domain = (char*) malloc(strlen(argv[0])+1);
  strcpy(domain,argv[0]);
  long_domain = (char*) malloc( strlen(domain) + strlen(subcommand_n) + 100);
  snprintf(long_domain,strlen(domain) + strlen(subcommand_n) + 2,"%s %s",domain,subcommand_n);

  cmd_global(argc, argv);
  return 0;
}
