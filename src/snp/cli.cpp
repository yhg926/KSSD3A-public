// Isolated Linux front end. Ordinary commands pass through; native evidence
// engines are pinned at build time and never receive reference truth or labels.
#include <boost/property_tree/json_parser.hpp>
#include <zlib.h>
#include <fcntl.h>
#include <sys/syscall.h>
#include <sys/wait.h>
#include <unistd.h>
#include <signal.h>
#include <algorithm>
#include <charconv>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <vector>
namespace fs=std::filesystem;
using std::string;
using Args=std::vector<string>;
using Row=std::map<string,string>;
static fs::path bin, executable;
static void need(bool v,const string &msg){if(!v)throw std::runtime_error(msg);}
static void usage(bool v,const string &msg){if(!v)throw std::invalid_argument(msg);}
struct Temp {
    fs::path p;
    explicit Temp(fs::path parent){
        string name=(parent/".kssd-snp-XXXXXX").string();
        need(mkdtemp(name.data())!=nullptr,"cannot create temporary directory under "+parent.string());
        p=name;
    }
    ~Temp(){std::error_code ec;fs::remove_all(p,ec);}
};
static std::vector<char*> ptrs(Args &a){
    std::vector<char*> v; for(auto &s:a)v.push_back(s.data());v.push_back(nullptr);return v;
}
static bool quick_request=false;
static pid_t start(Args a,int input=-1,fs::path output={},int sink=-1){
    need(!(quick_request && a[0]=="collector"),"full collection forbidden for quick sketches");
    if(sink>=0)a.insert(a.begin()+1,"--internal-snp-stream");
    a[0]=(a[0]=="ordinary"?executable:bin/a[0]).string();auto av=ptrs(a);auto pid=fork();need(pid>=0,"fork failed");
    if(!pid){
        if(input>=0 && dup2(input,0)<0)_exit(126);
        int fd=output.empty()?2:open(output.c_str(),O_CREAT|O_TRUNC|O_WRONLY,0600);
        if(fd<0||dup2(fd,1)<0)_exit(126);
        if(fd>2)close(fd);
        if(sink>=0){
            if(dup2(sink,3)<0 || fcntl(3,F_SETFD,0)<0)_exit(126);
        }
        execv(av[0],av.data());perror(av[0]);_exit(127);
    }
    return pid;
}
static void finish(pid_t p){
    int status=0;pid_t r;do{r=waitpid(p,&status,0);}while(r<0&&errno==EINTR);
    need(r==p&&WIFEXITED(status)&&WEXITSTATUS(status)==0,"native stage failed");
}
static void run(Args a,fs::path output={}){finish(start(a,-1,output));}
// The ordinary native reader forwards sequence and quality before its own filters.
static void collect_both(Args ordinary,Args evidence){
    int p[2];need(pipe2(p,O_CLOEXEC)==0,"pipe failed");
    auto y=start(evidence,p[0]);close(p[0]);
    auto x=start(ordinary,-1,{},p[1]);close(p[1]);
    std::exception_ptr problem;
    for(auto pid:{x,y})try{finish(pid);}catch(...){if(!problem)problem=std::current_exception();}
    if(problem)std::rethrow_exception(problem);
}
static boost::property_tree::ptree json(fs::path p){
    boost::property_tree::ptree t;boost::property_tree::read_json(p.string(),t);return t;
}
static Args split(const string &line){
    Args a;std::istringstream is(line);string v;while(std::getline(is,v,'\t'))a.push_back(v);return a;
}
template<class F> static void tsv(fs::path p,F body){
    std::ifstream in(p);string line;need(bool(std::getline(in,line)),"missing table: "+p.string());
    Args header=split(line);while(std::getline(in,line)){
        auto vals=split(line);need(vals.size()==header.size(),"malformed table: "+p.string());
        Row r;for(size_t i=0;i<vals.size();++i)r[header[i]]=vals[i];body(r);
    }need(in.eof(),"read failed: "+p.string());
}
static Row one(fs::path p){
    Row row;tsv(p,[&](Row &r){need(row.empty(),"expected a single result");row=r;});
    need(!row.empty(),"missing pair result");return row;
}
static Args suffixes(int f){
    Args v={".coverage",".flanks",".global.abundance",".global.consensus",".global.coverage",
        ".global.keys",".keys",".phase.gz",".probe",".route.json",".selector",".support",".totals"};
    if(f==0)v.insert(v.end(),{".calls",".calls_contract",".interior"});
    return v;
}
static void manifest(fs::path dir,int f,bool create){
    auto route=json(dir/"sample.route.json");need(route.get<int>("fold")==f,"inconsistent fold");
    fs::path m=dir/"schema.tsv";string line;std::ostringstream s;
    s<<"KSSD3-SNP-evidence\tprototype-1\t"<<f<<"\n";
    for(auto &ext:suffixes(f))s<<ext<<"\t"<<fs::file_size(dir/("sample"+ext))<<"\n";
    if(create){std::ofstream out(m);out<<s.str();out.close();need(bool(out),"manifest write failed");}
    else{std::ifstream in(m);std::ostringstream actual;actual<<in.rdbuf();
        need(actual.str()==s.str(),"missing, incompatible or truncated SNP evidence");}
}
static fs::path direct(const Args &reads,int f,fs::path dir){
    fs::create_directory(dir);auto pre=dir/"sample";
    Args cmd={"collector",std::to_string(f),pre};cmd.insert(cmd.end(),reads.begin(),reads.end());
    run(cmd);manifest(dir,f,true);return pre;
}
static void publish(fs::path from,fs::path to){
    need(syscall(SYS_renameat2,AT_FDCWD,from.c_str(),AT_FDCWD,to.c_str(),1)==0,
        "cannot publish output (existing destinations are never overwritten): "+to.string());
}
#include "cache_io.hpp"
struct Result{string route,estimate,status="ok",site_status="";double length=0,distance=0,identity=0;};
static void measure_sites(Result &result,const fs::path &w,fs::path a,fs::path b){
    run({"invariant",a,b,result.route,result.estimate},w/"sites.json");
    const auto sites=json(w/"sites.json");
    if(!sites.get<uint64_t>("comparable_invariant")){
        result.site_status="no_comparable_agreeing_sites";return;
    }
    const double length=sites.get<double>("effective_sites"),distance=sites.get<double>("snp_distance"),
                 identity=sites.get<double>("snp_identity_proxy");
    result.length=length;result.distance=distance;result.identity=identity;
    result.site_status=result.route+"_site_estimate";
}
static Result local_sites(string estimate,const fs::path &w,string a,string b,bool repaired,fs::path fixed_a={},fs::path fixed_b={}){
    Result result{"local",estimate};
    try{
        if(!repaired){run({"repair",a,w/"fixedA","--sites-only"});run({"repair",b,w/"fixedB","--sites-only"});}
        measure_sites(result,w,fixed_a.empty()?w/"fixedA":fixed_a,fixed_b.empty()?w/"fixedB":fixed_b);
    }catch(const std::exception &e){
        std::cerr<<"local site count unavailable: "<<e.what()<<"\n";
        result.site_status="local_site_count_failed";
    }
    return result;
}
static Result compare(int f,string a,string b,const fs::path &w,const Row& global,const Args *raw_a=nullptr,const Args *raw_b=nullptr,bool cached=false){
    auto ratio=w/"ratio.json";run({"profile","pair",a+".probe",b+".probe",ratio});
    int h=json(ratio).get<bool>("local");auto flag=[](string s){return json(s+".route.json").get<string>("candidate_local");};
    run({"dispatch",std::to_string(h),flag(a),flag(b)},w/"branch");
    int branch=-1;std::ifstream(w/"branch")>>branch;
    if(branch==-1)return {"unresolved","NA","insufficient_route_evidence"};
    if(branch==0){
        if(global.at("C")=="0")return {"global","NA","no_shared_contexts"};
        return {"global",global.at("estimate")};
    }
    if(!cached && branch==1 && f==0){
        uint32_t indices[]={0,1};
        std::ofstream(w/"pairs",std::ios::binary).write((const char*)indices,sizeof indices);
        run({"local0",w/"local",w/"pairs",a,b});
        auto r=one(w/"local/final.tsv");return local_sites(r.at("estimated_snps"),w,a,b,false);
    }
    need(branch==1||branch==2,"unsupported pair route");
    auto dest=w/"candidate";auto events=dest.string()+".events.tsv";
    fs::path fixed_a,fixed_b;
    if(branch==2)run({"rna",a,b,dest});
    else if(cached){
        fixed_a=cacheio::fixed(a,w/"repair-a");
        fixed_b=fs::equivalent(fs::path(a).parent_path(),fs::path(b).parent_path())?fixed_a:cacheio::fixed(b,w/"repair-b");
        run({"local4",fixed_a,fixed_b,dest});
    }
    else{
        run({"repair",a,w/"fixedA"});run({"repair",b,w/"fixedB"});
        run({"local4",w/"fixedA",w/"fixedB",dest});
    }
    string label=branch==2?"phase":"local";
    auto status=json(dest.string()+".json").get<string>("status");
    if(status!="observed_count")return {label,"NA",status};
    if(branch==2){
        if(raw_a || raw_b){
            Args cmd={"target_query",events,w/"phase.tsv",std::to_string(f),"--types",std::to_string(raw_a?raw_a->size():0),std::to_string(raw_b?raw_b->size():0)};
            if(raw_a)cmd.insert(cmd.end(),raw_a->begin(),raw_a->end());else cmd.push_back(a+".phase.gz");
            if(raw_b)cmd.insert(cmd.end(),raw_b->begin(),raw_b->end());else cmd.push_back(b+".phase.gz");
            run(cmd);
        } else run({"phase",a+".phase.gz",b+".phase.gz",events,w/"phase.tsv"});
        uint64_t count=0;tsv(w/"phase.tsv",[&](Row &r){count+=r.at("flag")=="0";});
        Result result{label,std::to_string(count)};
        try{
            // The normal quick comparison already collected the unmodified keys and flanks.
            measure_sites(result,w,a,b);
        }catch(const std::exception &e){
            std::cerr<<"phase site count unavailable: "<<e.what()<<"\n";
            result.site_status="phase_site_count_failed";
        }
        return result;
    }
    run({"center",events,w/"gate.tsv"});std::ofstream link(w/"link.tsv");
    link<<"event\tA0\tA1\tB0\tB1\tkeep\n";size_t i=0;
    tsv(w/"gate.tsv",[&](Row &r){link<<i++;for(auto k:{"A0","A1","B0","B1","mandatory_center"})link<<'\t'<<r.at(k);link<<'\n';});
    link.close();need(bool(link),"link table write failed");run({"link",w/"link.tsv",w/"linked.tsv"});
    std::set<string> kept;tsv(w/"linked.tsv",[&](Row &r){if(r.at("keep")=="1")kept.insert(r.at("component"));});
    return local_sites(std::to_string(kept.size()),w,a,b,true,fixed_a,fixed_b);
}
static string format_pair(int f,const Result& snps,const Row& counts){
    const auto shared=std::stoull(counts.at("C")), diff=std::stoull(counts.at("D")),
               bases=std::stoull(counts.at("M")), verified=std::stoull(counts.at("Dstar"));
    constexpr unsigned positions=10; // Fixed by this evidence schema: 20 object bits.
    need(verified<=diff && diff<=shared && diff<=bases && bases<=positions*static_cast<long double>(diff),
         "inconsistent counts from global comparison");
    std::ostringstream o;
    o<<"fold\troute\tstatus\tshared_global_contexts\tverified_global_differences\testimated_snps"
       "\tdifferent_objects\tco_distance\tco_ani_proxy\tdifferent_object_bases\tobject_base_identity"
       "\teffective_shared_ctx_est\tsnp_distance\tsnp_distance_status\tsnp_identity_proxy\n"
     <<f<<'\t'<<snps.route<<'\t'<<snps.status<<'\t'<<shared<<'\t'<<verified<<'\t'<<snps.estimate
     <<'\t'<<diff<<'\t'<<std::setprecision(17);
    if(!shared)o<<"NA\tNA\t"<<bases<<"\tNA";
    else{
        const double c=static_cast<double>(shared);
        o<<diff/c<<'\t'<<(shared-diff)/c<<'\t'<<bases<<'\t'<<1.-bases/(positions*c);
    }
    double identity=NAN;
    if(!snps.site_status.empty()){
        if(snps.length>0){
            o<<'\t'<<snps.length<<'\t'<<snps.distance;
            identity=snps.identity;
        }else o<<"\tNA\tNA";
        o<<'\t'<<snps.site_status;
    }else if(snps.route!="global")o<<"\tNA\tNA\tno_matched_length_for_route";
    else if(!shared)o<<"\tNA\tNA\tno_shared_contexts";
    else if(snps.status!="ok"||snps.estimate=="NA")o<<"\tNA\tNA\tsnp_estimate_unavailable";
    else{
        const auto a=std::stoull(counts.at("A")),b=std::stoull(counts.at("B"));
        need(shared<=a && shared<=b,"intersection exceeds a sample's context count");
        // Same expansion as the frozen SNP numerator, applied to C window starts.
        // The tenfold object-position overlap was already removed in estimated_snps.
        const double length=std::ldexp(static_cast<double>(a)*static_cast<double>(b),f)/shared;
        const double snp_count=std::stod(snps.estimate);
        need(std::isfinite(length)&&length>0&&std::isfinite(snp_count)&&snp_count>=0,
             "invalid SNP rate inputs");
        const double distance=snp_count/length;
        o<<'\t'<<length<<'\t'<<distance<<"\tmodel_estimate";
        if(distance<=1.)identity=1.-distance;
    }
    if(std::isfinite(identity)){
        char buf[64];auto r=std::to_chars(buf,buf+sizeof(buf),identity);
        need(r.ec==std::errc{},"identity formatting failed");o<<'\t';o.write(buf,r.ptr-buf);
    }else o<<"\tNA";
    o<<'\n';
    return o.str();
}
#include "quick_io.hpp"
static int command(const Args &v,bool sketch){
    Args reads,ref,query,ordinary;string out,name,fold;bool asone=false,quickmode=false,fullmode=false,cache=false;
    auto add=[](Args &a,const string &s){usage(a.empty(),"repeated sample argument");a.push_back(s);};
    for(size_t i=2;i<v.size();i++){
        auto s=v[i];auto val=[&](){usage(++i<v.size(),"missing value for "+s);return v[i];};
        if(s=="--snp-cache"){usage(sketch && !quickmode && !fullmode && !cache,"incompatible sketch mode");cache=true;continue;}
        if(s=="--snp-quick"){usage(sketch && !fullmode && !cache,"incompatible sketch mode");quickmode=true;continue;}
        if(s=="--snp-evidence"){usage(!quickmode && !cache,"incompatible sketch mode");fullmode=true;continue;}
        if(s=="--estimate-snps")continue;
        if(s=="--help"||s=="-?"){
            std::cout<<"sketch --snp-quick [-f0|-f4] -o NEW_DIR [--asone] FASTQ ... (reuse sketches; keep FASTQs accessible)\n"
                       "sketch --snp-cache [-f0|-f4] -o NEW_DIR [--asone] FASTQ ... (no FASTQs needed later; compare two caches; experimental)\n"
                       "sketch --snp-evidence [-f0|-f4] -o NEW_DIR [--asone] READS ... (ordinary sketch plus stored SNP evidence)\n"
                       "ani --estimate-snps [-f0|-f4] -r REF (-q QUERY | --qraw FASTQ) [--ref-mate FILE] [--query-mate FILE]\n"
                       "SNP distance (global route): estimated_snps / effective_shared_ctx_est, in SNPs per estimated comparable base.\n"
                       "The denominator is 2^fold * A * B / C for retained context counts A,B and intersection C; not mapped callable sites.\n"
                       "Local and phase, both folds: SNPs/(SNPs + comparable agreeing sketch sites); not whole-genome ANI.\n"
                       "snp_identity_proxy = 1 - snp_distance for a defined distance in [0,1]; otherwise NA.\n"
                       "Distinct diagnostic: co_distance = different_objects/shared_global_contexts; co_ani_proxy = 1 - co_distance.\n"
                       "This is whole-object identity. object_base_identity is per aligned object base. Both use 0..1; no shared contexts = NA.\n";
            return 0;
        }
        if(s=="-f"||s.rfind("-f",0)==0){usage(fold.empty(),"repeated fold");fold=s=="-f"?val():s.substr(2);continue;}
        if(s=="-o"){usage(out.empty(),"repeated output");out=val();continue;}
        if(!sketch){
            if(s=="-r")add(ref,val());
            else if(s=="-q"||s=="--qraw")add(query,val());
            else if(s=="--ref-mate"||s=="--query-mate"){
                auto &x=s=="--ref-mate"?ref:query;usage(x.size()==1,"specify primary FASTQ before its mate");x.push_back(val());
            }else usage(false,"unsupported SNP comparison argument: "+s);
        }else if(s=="--asone"||s=="-a")asone=true;
        else if(s=="--sample-name")name=val();
        else if(s=="-A"||s=="--abundance"||s=="--readsQC"||s=="--conflict"||s=="-T")ordinary.push_back(s);
        else if(s=="-n"||s=="-p"){ordinary.push_back(s);ordinary.push_back(val());}
        else if(s.size()>2&&s[0]=='-'&&(s[1]=='n'||s[1]=='p'))ordinary.push_back(s);
        else if(s[0]!='-')reads.push_back(s);
        else usage(false,"unsupported evidence-sketch argument: "+s);
    }
    usage(fold.empty()||fold=="4"||fold=="0","evidence requires -f0 or -f4");
    int f=fold.empty()?-1:std::stoi(fold);
    auto check_reads=[](const Args &files){for(auto &p:files)need(fs::is_regular_file(p),"expected a FASTQ file: "+p);};
    if(sketch){
        usage(!out.empty()&&!reads.empty(),"supply -o NEW_DIR and FASTQ");
        usage(reads.size()==1||asone,"multiple FASTQs require --asone");check_reads(reads);
        if(f<0)f=4;
        auto target=fs::absolute(out);need(!fs::exists(target),"output already exists");
        if(cache){usage(ordinary.empty() && name.empty(),"ordinary options are not used by --snp-cache");cacheio::build(target,f,reads);return 0;}
        if(quickmode){quick_request=true;usage(ordinary.empty() && name.empty(),"unsupported ordinary option for quick sketch");quickio::make(target,f,reads);return 0;}
        Temp t(target.parent_path());auto d=t.p/"sketch",e=d/"snp-evidence";fs::create_directories(e);
        Args cmd={"ordinary","sketch","-f",std::to_string(f),"-o",d};
        if(asone)cmd.push_back("--asone");
        if(!name.empty())cmd.insert(cmd.end(),{"--sample-name",name});
        cmd.insert(cmd.end(),ordinary.begin(),ordinary.end());cmd.insert(cmd.end(),reads.begin(),reads.end());
        collect_both(cmd,{"collector",std::to_string(f),e/"sample","/dev/stdin"});
        manifest(e,f,true);publish(d,target);return 0;
    }
    usage(!ref.empty()&&!query.empty(),"supply -r and -q or --qraw");
    bool cached=cacheio::is_cache(ref)||cacheio::is_cache(query);
    if(cached)usage(cacheio::is_cache(ref)&&cacheio::is_cache(query),"supply two SNP caches from the same fold");
    for(auto x:{ref,query}){
        if(!fs::is_directory(x[0])){check_reads(x);continue;}
        usage(x.size()==1,"a saved sketch cannot take a mate");
        if(cached){int g=cacheio::check(x[0]);if(f<0)f=g;usage(f==g,"incompatible fold");continue;}
        if(quickio::isquick(x)){int g=quickio::validate(x[0]);if(f<0)f=g;usage(f==g,"incompatible fold");continue;}
        auto e=fs::path(x[0])/"snp-evidence";
        need(fs::exists(e/"schema.tsv"),"sketch has no SNP evidence; rebuild it with sketch --snp-evidence");
        int g=json(e/"sample.route.json").get<int>("fold");usage(g==0||g==4,"unsupported saved fold");
        if(f<0)f=g;
        usage(f==g,"incompatible fold");manifest(e,f,false);
    }
    if(f<0)f=4;
    Temp t(fs::temp_directory_path());
    auto prepare=[&](const Args &x,string label)->fs::path{
        if(fs::is_directory(x[0]))return fs::path(x[0])/(cached?"sample":"snp-evidence/sample");
        return direct(x,f,t.p/label);
    };
    fs::path a,b;
    bool same=ref.size()==query.size() && std::equal(ref.begin(),ref.end(),query.begin(),
                                [](auto &x,auto &y){return fs::equivalent(x,y);});
    bool rawref=!fs::is_directory(ref[0]), rawquery=!fs::is_directory(query[0]),straight=false;
    const bool qr=quickio::isquick(ref),qq=quickio::isquick(query);
    quick_request=qr||qq;
    if(rawref||rawquery||qr||qq){
        auto step=[&](const Args& r,string label,string stage)->fs::path{
            auto d=t.p/label;fs::create_directory(d);auto prefix=d/"sample";
            Args cmd={stage,std::to_string(f),prefix};cmd.insert(cmd.end(),r.begin(),r.end());run(cmd);return prefix;
        };
        a=qr?(fs::path(ref[0])/"sample"):rawref?step(ref,"a0","quick"):prepare(ref,"a");
        b=same?a:qq?(fs::path(query[0])/"sample"):(rawquery?step(query,"b0","quick"):prepare(query,"b"));
        auto certified=[](const fs::path& p){return json(p.string()+".route.json").get<int>("candidate_local")==0;};
        bool proved_flags=certified(a)&&certified(b);
        if(proved_flags){
            auto ratio=t.p/"quick_ratio.json";
            run({"profile","pair",a.string()+".probe",b.string()+".probe",ratio});
            straight=!json(ratio).get<bool>("local");
        }
        if(!straight){
            // Recover original inputs only for the same targeted verification as the direct CLI.
            if(qr){ref=quickio::originals(ref[0]);rawref=true;}
            if(qq){query=same?ref:quickio::originals(query[0]);rawquery=true;}
            auto stage=proved_flags?"phaseonly":"deferred";
            if(rawref){fs::remove_all(t.p/"a0");a=step(ref,"a1",stage);}
            if(same)b=a;
            else if(rawquery){fs::remove_all(t.p/"b0");b=step(query,"b1",stage);}
        }
        std::cerr<<"quick_global_certified="<<(straight?1:0)<<"\n";
    }else{a=prepare(ref,"a");b=same?a:prepare(query,"b");}

    // Count over the same retained sketch keys regardless of which estimator handles SNPs.
    run({"global",std::to_string(f),a,b},t.p/"global.tsv");
    const Row global=one(t.p/"global.tsv");
    string line=format_pair(f,(straight?(global.at("C")=="0"?Result{"global","NA","no_shared_contexts"}:Result{"global",global.at("estimate")}):compare(f,a,b,t.p,global,rawref?&ref:nullptr,rawquery?&query:nullptr,cached)),global);
    if(out.empty())std::cout<<line;else{
        auto target=fs::absolute(out);Temp stage(target.parent_path());auto tmp=stage.p/"result";
        std::ofstream file(tmp);file<<line;file.close();need(bool(file),"result write failed");publish(tmp,target);
    }
    return 0;
}
extern "C" int kssd_snp_command(int argc,char **argv){
    try {
        executable=fs::read_symlink("/proc/self/exe");
        bin=executable.parent_path()/"snp";
        if (!fs::is_regular_file(bin/"collector"))
            bin=executable.parent_path().parent_path()/"libexec/kssd3a";
        signal(SIGPIPE,SIG_IGN);
        return command(Args(argv,argv+argc),string(argv[1])=="sketch");
    } catch(const std::invalid_argument &e){std::cerr<<"usage: "<<e.what()<<"\n";return 64;}
      catch(const std::exception &e){std::cerr<<"kssd3a: "<<e.what()<<"\n";return 2;}
}
