# MNEMOSYNE build, for MSYS2 mingw32-make on Windows and GNU make on Linux.
#   mingw32-make BUILD_DIR=build -j8 all
#   mingw32-make BUILD_DIR=build check
# Generic code is compiled for baseline x86-64. Only the kernel files get -mavx, -mavx2 -mfma or
# -mavx512f, and the binary picks a kernel at run time from CPUID, so one binary runs on any x86-64.

ifeq ($(OS),Windows_NT)
SHELL := cmd
.SHELLFLAGS := /C
EXEEXT := .exe
THREAD_FLAGS :=
STATIC_FLAGS := -static
native_path = $(subst /,\,$1)
define ensure_dir
if not exist "$(call native_path,$1)" mkdir "$(call native_path,$1)"
endef
define remove_dir
if exist "$(call native_path,$1)" rmdir /S /Q "$(call native_path,$1)"
endef
define run_binary
"$(call native_path,$1)"
endef
else
SHELL := /bin/sh
.SHELLFLAGS := -ec
EXEEXT :=
THREAD_FLAGS := -pthread
STATIC_FLAGS :=
native_path = $1
define ensure_dir
mkdir -p "$1"
endef
define remove_dir
rm -rf "$1"
endef
define run_binary
"$1"
endef
endif

ifeq ($(origin CXX), default)
CXX := clang++
endif
CONFIG ?= release
BUILD_DIR ?= build
OBJ_DIR := $(BUILD_DIR)/obj
BIN_DIR := $(BUILD_DIR)/bin

WARNINGS := -Wall -Wextra -Wpedantic -Wshadow -Wconversion -Werror=return-type
ifeq ($(CONFIG),debug)
OPT_FLAGS := -O0 -g3
else ifeq ($(CONFIG),release)
OPT_FLAGS := -O3 -DNDEBUG
else
$(error Unsupported CONFIG '$(CONFIG)'; use CONFIG=release or CONFIG=debug)
endif

CPPFLAGS += -Isrc
CXXFLAGS += -std=c++23 $(WARNINGS) $(OPT_FLAGS) $(THREAD_FLAGS)
LDFLAGS += $(THREAD_FLAGS) $(STATIC_FLAGS)
DEPFLAGS := -MMD -MP

AVX_FLAGS := -mavx
AVX2_FLAGS := -mavx2 -mfma
AVX512_FLAGS := -mavx512f -mavx2 -mfma

# The compiler and every flag of the last build in BUILD_DIR are kept in flags.stamp. When they change
# (CXX, CONFIG or any flag), the old objects and binaries are deleted, so everything is rebuilt instead of
# objects from two configurations being linked together. Deleting does not rely on timestamps: this
# make compares them to the second, and a stamp newer by a fraction of a second would not trigger a
# rebuild.
FLAGS_STAMP := $(BUILD_DIR)/flags.stamp
FLAGS_TEXT := $(CXX) | $(CPPFLAGS) | $(CXXFLAGS) | $(AVX_FLAGS) | $(AVX2_FLAGS) | $(AVX512_FLAGS) | $(LDFLAGS)
ifneq ($(file < $(FLAGS_STAMP)),$(FLAGS_TEXT))
$(shell $(call remove_dir,$(OBJ_DIR)))
$(shell $(call remove_dir,$(BIN_DIR)))
$(shell $(call ensure_dir,$(BUILD_DIR)))
$(file > $(FLAGS_STAMP),$(FLAGS_TEXT))
endif

LIB_SRCS := \
	src/analysis/bonds.cpp \
	src/analysis/clusters.cpp \
	src/analysis/components.cpp \
	src/analysis/density_profile.cpp \
	src/analysis/endpoint_family.cpp \
	src/analysis/endpoint_operating.cpp \
	src/analysis/endpoint_scan.cpp \
	src/analysis/msd.cpp \
	src/analysis/network.cpp \
	src/analysis/order.cpp \
	src/analysis/order_events.cpp \
	src/analysis/order_thresholds.cpp \
	src/analysis/overlap.cpp \
	src/analysis/run_reader.cpp \
	src/analysis/risk/event_log.cpp \
	src/analysis/risk/frame_plan.cpp \
	src/analysis/risk/risk_fit.cpp \
	src/analysis/risk/risk_rows.cpp \
	src/analysis/risk/risk_score.cpp \
	src/analysis/risk/rows_file.cpp \
	src/analysis/shuffle.cpp \
	src/analysis/strain_response.cpp \
	src/analysis/stress_acf.cpp \
	src/analysis/survival.cpp \
	src/app/analyze_components.cpp \
	src/app/analyze_density.cpp \
	src/app/analyze_order.cpp \
	src/app/analyze_stress.cpp \
	src/app/command_analyze.cpp \
	src/app/command_bench_forces.cpp \
	src/app/command_export.cpp \
	src/app/command_info.cpp \
	src/app/command_order_endpoints.cpp \
	src/app/command_order_survival.cpp \
	src/app/command_order_thresholds.cpp \
	src/app/command_risk_fit.cpp \
	src/app/command_risk_rows.cpp \
	src/app/command_risk_score.cpp \
	src/app/command_run.cpp \
	src/app/command_strain_response.cpp \
	src/app/command_validate.cpp \
	src/app/frame_range.cpp \
	src/app/order_operating.cpp \
	src/app/risk_paths.cpp \
	src/app/run_output.cpp \
	src/app/run_start.cpp \
	src/cli/option_table.cpp \
	src/cli/parse_arguments.cpp \
	src/core/state.cpp \
	src/exec/executor.cpp \
	src/forces/bend.cpp \
	src/forces/fene.cpp \
	src/forces/force_field.cpp \
	src/forces/neighbor_list.cpp \
	src/forces/wca.cpp \
	src/forces/wca_avx.cpp \
	src/forces/wca_avx2.cpp \
	src/forces/wca_avx512.cpp \
	src/forces/wca_scalar.cpp \
	src/graph/bead_reference.cpp \
	src/graph/frame_graph.cpp \
	src/graph/resistance.cpp \
	src/graph/shortest_path.cpp \
	src/graph/sticker_chains.cpp \
	src/io/bitpack.cpp \
	src/io/checkpoint.cpp \
	src/io/crc32c.cpp \
	src/io/energy_codec.cpp \
	src/io/event_codec.cpp \
	src/io/frame_codec.cpp \
	src/io/graph_codec.cpp \
	src/io/json.cpp \
	src/io/lock.cpp \
	src/io/npy.cpp \
	src/io/record.cpp \
	src/io/sha256.cpp \
	src/io/text.cpp \
	src/io/topology_codec.cpp \
	src/linalg/spd.cpp \
	src/linalg/spd_avx2.cpp \
	src/linalg/spd_scalar.cpp \
	src/md/integrator.cpp \
	src/md/params.cpp \
	src/md/strain.cpp \
	src/md/thermostat.cpp \
	src/md/velocities.cpp \
	src/model/gas_init.cpp \
	src/model/lattice_init.cpp \
	src/model/slab_init.cpp \
	src/model/topology.cpp \
	src/simd/isa.cpp \
	src/stats/block_reduce.cpp \
	src/stats/bootstrap.cpp \
	src/stats/calibration.cpp \
	src/stats/poisson_strata.cpp \
	src/stickers/graph.cpp \
	src/stickers/model.cpp \
	src/stickers/params.cpp \
	src/stickers/reactions.cpp \
	src/stickers/terms.cpp \
	src/stress/backbone.cpp \
	src/stress/pressure.cpp \
	src/stress/rows.cpp \
	src/validate/cases.cpp \
	src/validate/check_ladders.cpp \
	src/validate/check_pairs.cpp \
	src/validate/check_step.cpp \
	src/validate/jobs.cpp \
	src/validate/ladder_reference.cpp \
	src/validate/pair_reference.cpp \
	src/validate/reference_energy.cpp \
	src/validate/report.cpp \
	src/validate/run_observables.cpp \
	src/validate/sampler.cpp \
	src/validate/statistics.cpp

APP_SRCS := src/app/main.cpp

TEST_SRCS := \
	tests/test_analysis.cpp \
	tests/test_arguments.cpp \
	tests/test_endpoint_operating.cpp \
	tests/test_endpoints.cpp \
	tests/test_executor.cpp \
	tests/test_forces.cpp \
	tests/test_graph.cpp \
	tests/test_io.cpp \
	tests/test_main.cpp \
	tests/test_md.cpp \
	tests/test_neighbor_list.cpp \
	tests/test_order_events.cpp \
	tests/test_restart.cpp \
	tests/test_risk.cpp \
	tests/test_slab.cpp \
	tests/test_stats.cpp \
	tests/test_stickers.cpp \
	tests/test_strain.cpp \
	tests/test_stress.cpp \
	tests/test_support.cpp \
	tests/test_topology.cpp \
	tests/test_validate.cpp

LIB_OBJS := $(LIB_SRCS:%.cpp=$(OBJ_DIR)/%.o)
APP_OBJS := $(APP_SRCS:%.cpp=$(OBJ_DIR)/%.o)
TEST_OBJS := $(TEST_SRCS:%.cpp=$(OBJ_DIR)/%.o)
DEPS := $(LIB_OBJS:.o=.d) $(APP_OBJS:.o=.d) $(TEST_OBJS:.o=.d)

APP_BIN := $(BIN_DIR)/mnemo$(EXEEXT)
TEST_BIN := $(BIN_DIR)/mnemo_tests$(EXEEXT)

.PHONY: all app tests check clean

all: app tests

app: $(APP_BIN)

tests: $(TEST_BIN)

check: $(TEST_BIN)
	@$(call run_binary,$(TEST_BIN))

$(APP_BIN): $(LIB_OBJS) $(APP_OBJS)
	@$(call ensure_dir,$(@D))
	$(CXX) $^ -o $@ $(LDFLAGS)

$(TEST_BIN): $(LIB_OBJS) $(TEST_OBJS)
	@$(call ensure_dir,$(@D))
	$(CXX) $^ -o $@ $(LDFLAGS)

$(OBJ_DIR)/%.o: %.cpp
	@$(call ensure_dir,$(@D))
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(DEPFLAGS) -c $< -o $@

$(OBJ_DIR)/tests/%.o: CPPFLAGS += -Itests
$(OBJ_DIR)/src/forces/wca_avx.o: CXXFLAGS += $(AVX_FLAGS)
$(OBJ_DIR)/src/forces/wca_avx2.o: CXXFLAGS += $(AVX2_FLAGS)
$(OBJ_DIR)/src/forces/wca_avx512.o: CXXFLAGS += $(AVX512_FLAGS)
$(OBJ_DIR)/src/linalg/spd_avx2.o: CXXFLAGS += $(AVX2_FLAGS)

clean:
	@$(call remove_dir,$(BUILD_DIR))

-include $(DEPS)
