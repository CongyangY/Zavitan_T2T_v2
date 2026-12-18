// Read BAM directly to avoid formatting hundreds of GB of bases as SAM.
#include <htslib/sam.h>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <cstring>
int main(int argc, char** argv) {
    if (argc!=3 && argc!=4) return 2;
    // For rescued sort runs compare primary SA entries with actual split records.
    FILE* splits = argc==4 ? fopen(argv[3],"w") : nullptr;
    if (argc==4 && !splits) return 2;
    auto in=sam_open(argv[1],"rb");
    if (!in || hts_set_threads(in,splits ? 2 : 10)<0) return 3;
    auto h=sam_hdr_read(in);
    auto b=bam_init1();
    auto out=fopen(argv[2],"w");
    if (!h || !b || !out) return 4;
    int ret;
    long long prim=0,sup=0,sec=0,unmapped=0;
    int32_t tid=-1;
    hts_pos_t pos=-1;
    while ((ret=sam_read1(in,h,b))>=0) {
        auto flag=b->core.flag;
        auto t=b->core.tid<0 ? INT32_MAX : b->core.tid;
        if (t<tid || (t==tid && b->core.pos<pos)) return 5;
        tid=t; pos=b->core.pos;
        bool primary=!(flag&(BAM_FSECONDARY|BAM_FSUPPLEMENTARY));
        prim+=primary; sup+=!!(flag&BAM_FSUPPLEMENTARY); sec+=!!(flag&BAM_FSECONDARY); unmapped+=!!(flag&BAM_FUNMAP);
        if (splits) {
            if (primary) {
                auto tag=bam_aux_get(b, "SA");
                const char* sa=tag ? bam_aux2Z(tag) : nullptr;
                while (sa && (sa=strchr(sa, ';'))) {
                    fprintf(splits, "%s\t1\n", bam_get_qname(b));
                    ++sa;
                }
            } else if (flag&BAM_FSUPPLEMENTARY) {
                fprintf(splits, "%s\t-1\n", bam_get_qname(b));
            }
        }
        if (fprintf(out,"%s\t%d\n",bam_get_qname(b),flag)<0) return 6;
    }
    if (splits && fclose(splits)) return 7;
    if (ret!=-1 || fclose(out) || sam_close(in)) return 7;
    printf("%s\t%lld\t%lld\t%lld\t%lld\n",argv[1],prim,sec,sup,unmapped);
    sam_hdr_destroy(h); bam_destroy1(b);
}
