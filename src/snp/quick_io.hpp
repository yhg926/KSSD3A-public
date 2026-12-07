// Included in the native CLI after its storage and JSON helpers.
#include <openssl/evp.h>
#include <memory>
#include <sys/stat.h>
namespace quickio {
using Tree=boost::property_tree::ptree;
const Args extensions={".global.abundance",".global.consensus",".global.coverage",".global.keys",".probe",".route.json"};
static string digest(const fs::path &p){
    std::ifstream in(p,std::ios::binary);
    need(bool(in),"quick sketch needs original FASTQ: "+p.string());
    std::unique_ptr<EVP_MD_CTX,decltype(&EVP_MD_CTX_free)> ctx(EVP_MD_CTX_new(),EVP_MD_CTX_free);
    need(ctx && EVP_DigestInit_ex(ctx.get(),EVP_sha256(),nullptr)==1,"initialize SHA256");
    std::vector<char> buf(256*1024);
    while(in){in.read(buf.data(),buf.size());need(EVP_DigestUpdate(ctx.get(),buf.data(),in.gcount())==1,"compute SHA256");}
    need(in.eof() && !in.bad(),"read FASTQ checksum");
    unsigned char h[EVP_MAX_MD_SIZE];unsigned n=0;
    need(EVP_DigestFinal_ex(ctx.get(),h,&n)==1 && n==32,"finish SHA256");
    std::ostringstream out;for(unsigned i=0;i<n;i++)out<<std::setw(2)<<std::setfill('0')<<std::hex<<int(h[i]);
    return out.str();
}
static fs::path header(const fs::path &d){return d/"quick.json";}
static bool isquick(const Args &x){return fs::is_directory(x[0]) && fs::is_regular_file(header(x[0]));}
static void make(const fs::path &target,int fold,const Args &reads){
    Temp t(target.parent_path());auto d=t.p/"payload";fs::create_directory(d);auto p=d/"sample";
    Tree m,list,sizes;m.put("format","kssd3a/quick/d3c4840/1");m.put("fold",fold);
    Args cmd={"quick",std::to_string(fold),p};
    std::vector<struct stat> before;
    for(auto &r:reads){
        auto path=fs::canonical(r);struct stat s{};need(stat(path.c_str(),&s)==0,"stat input");
        before.push_back(s);Tree row;row.put("path",path.string());row.put("sha256",digest(path));
        list.push_back({"",row});cmd.push_back(path);
    }
    run(cmd);size_t i=0;
    for(auto &v:list){
        struct stat s{};const auto &a=before.at(i++);
        need(stat(v.second.get<string>("path").c_str(),&s)==0 && a.st_dev==s.st_dev && a.st_ino==s.st_ino &&
             a.st_size==s.st_size && a.st_ctim.tv_sec==s.st_ctim.tv_sec && a.st_ctim.tv_nsec==s.st_ctim.tv_nsec,
             "FASTQ changed during sketch");
    }
    for(auto &ext:extensions){Tree size;size.put_value(fs::file_size(p.string()+ext));sizes.push_back({ext,size});}
    m.add_child("reads",list);m.add_child("sizes",sizes);
    boost::property_tree::write_json(header(d).string(),m);publish(d,target);
}
static int validate(const fs::path &d){
    auto m=json(header(d));need(m.get<string>("format")=="kssd3a/quick/d3c4840/1","unsupported quick sketch");
    int f=m.get<int>("fold");need(f==0||f==4,"bad quick fold");
    auto &sizes=m.get_child("sizes");need(sizes.size()==extensions.size(),"invalid quick manifest");
    for(auto &ext:extensions){
        auto it=sizes.find(ext);need(it!=sizes.not_found() && fs::file_size((d/"sample").string()+ext)==it->second.get_value<uint64_t>(),"truncated quick sketch: "+ext);
    }
    need(json(d/"sample.route.json").get<int>("fold")==f,"quick fold mismatch");
    return f;
}
static Args originals(const fs::path &d){
    auto m=json(header(d));Args reads;
    for(auto &v:m.get_child("reads")){
        auto r=v.second.get<string>("path");need(fs::is_regular_file(r),"additional evidence needs original FASTQ: "+r);
        need(digest(r)==v.second.get<string>("sha256"),"additional evidence FASTQ checksum mismatch: "+r);
        reads.push_back(r);
    }
    need(!reads.empty(),"missing quick source manifest");return reads;
}
}
