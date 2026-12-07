#pragma once
#include <sys/file.h>
namespace cacheio {
static bool is_cache(const Args &a){return a.size()==1 && fs::is_regular_file(fs::path(a[0])/"snp-cache.tsv");}
static string schema(const fs::path &dir,int fold){
    std::ostringstream s;s<<"KSSD3-SNP-cache\t2\t"<<fold<<"\n";
    for(auto suffix:{".keys",".totals",".support",".flanks",".probe",".route.json",".phase.gz",
                     ".global.keys",".global.coverage",".global.abundance",".global.consensus"})
        s<<suffix<<'\t'<<fs::file_size(dir/(string("sample")+suffix))<<'\n';
    return s.str();
}
static string fixed_schema(const fs::path &dir){
    std::ostringstream s;s<<"KSSD3-SNP-local\t1\n";
    for(auto ext:{".keys",".totals",".support",".flanks"})
        s<<ext<<'\t'<<fs::file_size(dir/(string("sample")+ext))<<'\n';
    return s.str();
}
static void repair(const fs::path &pre,const fs::path &dir){
    fs::create_directory(dir);
    run({"repair",pre,dir/"sample","--sites-only"});
    std::ofstream m(dir/"manifest");m<<fixed_schema(dir);m.close();need(bool(m),"local cache write failed");
}
static fs::path fixed(const fs::path &pre,const fs::path &scratch){
    auto root=pre.parent_path(),ready=root/"local";
    auto valid=[&](){
        if(!fs::exists(ready))return false;
        std::ifstream m(ready/"manifest");std::ostringstream actual;actual<<m.rdbuf();
        need(actual.str()==fixed_schema(ready),"incomplete local cache");return true;
    };
    if(valid())return ready/"sample";
    if(access(root.c_str(),W_OK)!=0){repair(pre,scratch);return scratch/"sample";}
    // Lock one sample at a time. A concurrent comparison can only see a
    // complete derivative, and a failed builder does not poison the base cache.
    struct Lock{int fd;~Lock(){if(fd>=0)close(fd);}} lock{open(root.c_str(),O_RDONLY|O_DIRECTORY|O_CLOEXEC)};
    need(lock.fd>=0 && flock(lock.fd,LOCK_EX)==0,"cannot lock SNP cache directory");
    if(!valid()){
        Temp t(root);auto dir=t.p/"local";repair(pre,dir);publish(dir,ready);
    }
    return ready/"sample";
}
static int check(const fs::path &dir){
    int f=json(dir/"sample.route.json").get<int>("fold");need(f==0||f==4,"unsupported cache fold");
    std::ifstream in(dir/"snp-cache.tsv");std::ostringstream bytes;bytes<<in.rdbuf();
    need(bytes.str()==schema(dir,f),"incomplete or incompatible SNP cache");return f;
}
static void build(const fs::path &target,int f,const Args &reads){
    Temp t(target.parent_path());auto d=t.p/"cache";fs::create_directory(d);
    auto pre=(d/"sample").string();
    std::vector<std::pair<uintmax_t,fs::file_time_type>> signature;
    auto state=[&](const string &r){return std::make_pair(fs::file_size(r),fs::last_write_time(r));};
    for(auto &r:reads)signature.push_back(state(r));
    for(auto stage:{"cache_counts","cache_flanks"}){
        Args cmd={stage,std::to_string(f),pre};cmd.insert(cmd.end(),reads.begin(),reads.end());run(cmd);
        for(size_t i=0;i<reads.size();++i)need(state(reads[i])==signature[i],"FASTQ changed during sketch construction");
    }
    if(json(pre+".route.json").get<int>("candidate_local")==1)repair(pre,d/"local");
    for(auto ext:{".coverage",".selector"})fs::remove(pre+ext);
    std::ofstream m(d/"snp-cache.tsv");m<<schema(d,f);m.close();need(bool(m),"cache manifest write failed");
    publish(d,target);
}
}
