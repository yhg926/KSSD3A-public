# Native single-sample evidence and pair comparison stages.
SNP_CPU := $(shell $(CC) -dumpmachine)
ifneq (,$(filter x86_64% i386% i486% i586% i686%,$(SNP_CPU)))
SNP_CPU_FLAG := -DQC_POPCNT_BUILT=1
SNP_POPCNT_OBJ := $(OBJDIR)/snp/popcnt.o
endif
SNP_CFLAGS = $(KSSD_CFLAGS) -ffunction-sections -fdata-sections
SNP_CXXFLAGS = $(CXXFLAGS) -std=c++17 -O2 -ffunction-sections -fdata-sections
$(OBJDIR)/snp $(BINDIR)/snp:
	mkdir -p $@

$(OBJDIR)/snp/collector.o: src/snp/collect/collector.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS)  -MMD -MP -c $< -o $@

$(OBJDIR)/snp/route.o: src/snp/route/route.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS)  -MMD -MP -c $< -o $@

$(OBJDIR)/snp/range.o: src/snp/range.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS)  -MMD -MP -c $< -o $@

$(OBJDIR)/snp/smooth.o: src/snp/qc/reads_qc_smooth.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS)  -MMD -MP -c $< -o $@

$(OBJDIR)/snp/dispatch.o: src/snp/route/dispatch.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS)  -MMD -MP -c $< -o $@

$(OBJDIR)/snp/global.o: src/snp/global/global_pair.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS)  -MMD -MP -c $< -o $@

$(OBJDIR)/snp/profile.o: src/snp/route/profile.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS)  -MMD -MP -c $< -o $@

$(OBJDIR)/snp/repair.o: src/snp/events/repair.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS)  -MMD -MP -c $< -o $@

$(OBJDIR)/snp/local4.o: src/snp/events/anchor_compare.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS)  -MMD -MP -c $< -o $@

$(OBJDIR)/snp/center.o: src/snp/events/center_filter.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS)  -MMD -MP -c $< -o $@

$(OBJDIR)/snp/link.o: src/snp/events/link_windows.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS)  -MMD -MP -c $< -o $@

$(OBJDIR)/snp/rna.o: src/snp/events/phase_anchors.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS)  -MMD -MP -c $< -o $@

$(OBJDIR)/snp/phase.o: src/snp/events/query.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS)  -MMD -MP -c $< -o $@

$(OBJDIR)/snp/local.o: src/snp/compare/local.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS)  -MMD -MP -c $< -o $@

$(OBJDIR)/snp/pipeline.o: src/snp/compare/pipeline.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS)  -MMD -MP -c $< -o $@

$(OBJDIR)/snp/reduce.o: src/snp/compare/reduce.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS) -Dmain=nr_reduce_main -MMD -MP -c $< -o $@

$(OBJDIR)/snp/engine.o: src/snp/compare/engine.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS)  -MMD -MP -c $< -o $@

$(OBJDIR)/snp/near.o: src/snp/compare/near.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS)  -MMD -MP -c $< -o $@

$(OBJDIR)/snp/neighbors.o: src/snp/compare/neighbors.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS) -Dmain=local_search_main -MMD -MP -c $< -o $@

$(OBJDIR)/snp/portable.o: src/snp/compare/end_neighbors.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS) -Dmain=endpoint_portable -MMD -MP -c $< -o $@

$(OBJDIR)/snp/cpu.o: src/snp/compare/popcnt_dispatch.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS) -DQC_DISPATCH_NO_MAIN $(SNP_CPU_FLAG) -MMD -MP -c $< -o $@

$(OBJDIR)/snp/overlap.o: src/snp/events/overlap.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS)  -MMD -MP -c $< -o $@

$(OBJDIR)/snp/edlib.o: src/snp/vendor/edlib/edlib.cpp | $(OBJDIR)/snp
	$(CXX) $(SNP_CXXFLAGS) $(CPPFLAGS)  -MMD -MP -c $< -o $@

$(OBJDIR)/snp/popcnt.o: src/snp/compare/end_neighbors.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS) -Dmain=endpoint_popcnt -mpopcnt -MMD -MP -c $< -o $@

$(OBJDIR)/snp/cli.o: src/snp/cli.cpp src/snp/quick_io.hpp | $(OBJDIR)/snp
	$(CXX) $(SNP_CXXFLAGS) $(CPPFLAGS) -DBOOST_BIND_GLOBAL_PLACEHOLDERS -MMD -MP -c $< -o $@

$(BINDIR)/snp/collector: $(OBJDIR)/snp/collector.o $(OBJDIR)/snp/route.o $(OBJDIR)/snp/range.o $(OBJDIR)/snp/smooth.o | $(BINDIR)/snp
	$(CXX) $(OMPFLAGS) $(LDFLAGS) -Wl,--gc-sections $^ -o $@ $(LDLIBS)

$(BINDIR)/snp/dispatch: $(OBJDIR)/snp/dispatch.o | $(BINDIR)/snp
	$(CXX) $(OMPFLAGS) $(LDFLAGS) -Wl,--gc-sections $^ -o $@ $(LDLIBS)

$(BINDIR)/snp/global: $(OBJDIR)/snp/global.o | $(BINDIR)/snp
	$(CXX) $(OMPFLAGS) $(LDFLAGS) -Wl,--gc-sections $^ -o $@ $(LDLIBS)

$(BINDIR)/snp/profile: $(OBJDIR)/snp/profile.o | $(BINDIR)/snp
	$(CXX) $(OMPFLAGS) $(LDFLAGS) -Wl,--gc-sections $^ -o $@ $(LDLIBS)

$(BINDIR)/snp/repair: $(OBJDIR)/snp/repair.o | $(BINDIR)/snp
	$(CXX) $(OMPFLAGS) $(LDFLAGS) -Wl,--gc-sections $^ -o $@ $(LDLIBS)

$(BINDIR)/snp/local4: $(OBJDIR)/snp/local4.o | $(BINDIR)/snp
	$(CXX) $(OMPFLAGS) $(LDFLAGS) -Wl,--gc-sections $^ -o $@ $(LDLIBS)

$(BINDIR)/snp/center: $(OBJDIR)/snp/center.o | $(BINDIR)/snp
	$(CXX) $(OMPFLAGS) $(LDFLAGS) -Wl,--gc-sections $^ -o $@ $(LDLIBS)

$(BINDIR)/snp/link: $(OBJDIR)/snp/link.o | $(BINDIR)/snp
	$(CXX) $(OMPFLAGS) $(LDFLAGS) -Wl,--gc-sections $^ -o $@ $(LDLIBS)

$(BINDIR)/snp/rna: $(OBJDIR)/snp/rna.o | $(BINDIR)/snp
	$(CXX) $(OMPFLAGS) $(LDFLAGS) -Wl,--gc-sections $^ -o $@ $(LDLIBS)

$(BINDIR)/snp/phase: $(OBJDIR)/snp/phase.o | $(BINDIR)/snp
	$(CXX) $(OMPFLAGS) $(LDFLAGS) -Wl,--gc-sections $^ -o $@ $(LDLIBS)

$(BINDIR)/snp/local0: $(OBJDIR)/snp/local.o $(OBJDIR)/snp/pipeline.o $(OBJDIR)/snp/reduce.o $(OBJDIR)/snp/engine.o $(OBJDIR)/snp/near.o $(OBJDIR)/snp/neighbors.o $(OBJDIR)/snp/portable.o $(OBJDIR)/snp/cpu.o $(OBJDIR)/snp/overlap.o $(OBJDIR)/snp/edlib.o $(SNP_POPCNT_OBJ) | $(BINDIR)/snp
	$(CXX) $(OMPFLAGS) $(LDFLAGS) -Wl,--gc-sections $^ -o $@ $(LDLIBS)

SNP_STAGES := $(BINDIR)/snp/collector $(BINDIR)/snp/dispatch $(BINDIR)/snp/global $(BINDIR)/snp/profile $(BINDIR)/snp/repair $(BINDIR)/snp/local4 $(BINDIR)/snp/center $(BINDIR)/snp/link $(BINDIR)/snp/rna $(BINDIR)/snp/phase $(BINDIR)/snp/local0

-include $(wildcard $(OBJDIR)/snp/*.d)

# Direct-only helpers do not change the complete saved evidence format.
$(OBJDIR)/snp/quick.o: src/snp/collect/quick.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS) -DQUICK_PACKED -MMD -MP -c $< -o $@
$(BINDIR)/snp/quick: $(OBJDIR)/snp/quick.o $(OBJDIR)/snp/range.o $(OBJDIR)/snp/smooth.o | $(BINDIR)/snp
	$(CXX) $(OMPFLAGS) $(LDFLAGS) -Wl,--gc-sections $^ -o $@ $(LDLIBS)

$(OBJDIR)/snp/deferred.o: src/snp/collect/collector.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS) -DSNP_DEFER_PHASE -MMD -MP -c $< -o $@
$(BINDIR)/snp/deferred: $(OBJDIR)/snp/deferred.o $(OBJDIR)/snp/range.o $(OBJDIR)/snp/smooth.o $(OBJDIR)/snp/route.o | $(BINDIR)/snp
	$(CXX) $(OMPFLAGS) $(LDFLAGS) -Wl,--gc-sections $^ -o $@ $(LDLIBS)

$(OBJDIR)/snp/phaseonly.o: src/snp/collect/collector.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS) -DSNP_DEFER_PHASE -DSNP_PHASE_ONLY -MMD -MP -c $< -o $@
$(BINDIR)/snp/phaseonly: $(OBJDIR)/snp/phaseonly.o $(OBJDIR)/snp/range.o $(OBJDIR)/snp/smooth.o $(OBJDIR)/snp/route.o | $(BINDIR)/snp
	$(CXX) $(OMPFLAGS) $(LDFLAGS) -Wl,--gc-sections $^ -o $@ $(LDLIBS)

$(OBJDIR)/snp/target_query.o: src/snp/events/target_query.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS)  -MMD -MP -c $< -o $@
$(BINDIR)/snp/target_query: $(OBJDIR)/snp/target_query.o | $(BINDIR)/snp
	$(CXX) $(OMPFLAGS) $(LDFLAGS) -Wl,--gc-sections $^ -o $@ $(LDLIBS)

SNP_STAGES += $(BINDIR)/snp/quick $(BINDIR)/snp/deferred $(BINDIR)/snp/phaseonly $(BINDIR)/snp/target_query

$(OBJDIR)/snp/invariant%.o: src/snp/events/invariant%.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS) -MMD -MP -c $< -o $@
$(OBJDIR)/snp/invariant.o: src/snp/events/invariant.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS) -MMD -MP -c $< -o $@
$(BINDIR)/snp/invariant: $(OBJDIR)/snp/invariant.o $(OBJDIR)/snp/invariant_center.o | $(BINDIR)/snp
	$(CXX) $(OMPFLAGS) $(LDFLAGS) -Wl,--gc-sections $^ -o $@ $(LDLIBS)
SNP_STAGES += $(BINDIR)/snp/invariant

$(OBJDIR)/snp/cache_counts.o: src/snp/collect/collector.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS) -DSNP_CACHE_COUNTS -MMD -MP -c $< -o $@
$(BINDIR)/snp/cache_counts: $(OBJDIR)/snp/cache_counts.o $(OBJDIR)/snp/route.o $(OBJDIR)/snp/range.o $(OBJDIR)/snp/smooth.o | $(BINDIR)/snp
	$(CXX) $(OMPFLAGS) $(LDFLAGS) -Wl,--gc-sections $^ -o $@ $(LDLIBS)
$(OBJDIR)/snp/cache_flanks.o: src/snp/collect/cache_flanks.c | $(OBJDIR)/snp
	$(CC) $(SNP_CFLAGS) $(CPPFLAGS) -MMD -MP -c $< -o $@
$(BINDIR)/snp/cache_flanks: $(OBJDIR)/snp/cache_flanks.o | $(BINDIR)/snp
	$(CXX) $(OMPFLAGS) $(LDFLAGS) -Wl,--gc-sections $^ -o $@ $(LDLIBS)
SNP_STAGES += $(BINDIR)/snp/cache_counts $(BINDIR)/snp/cache_flanks
