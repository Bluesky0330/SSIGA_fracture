PROGRAM_NAME	= SIGA

# INPUT_NAME := pwhv3_IGA
# INPUT_NAME := pwh_loc_64x64
# INPUT_NAME := SCCHP_one_eighth_0.4_coarse
# INPUT_NAME := SCCHP_one_eighth_0.4_fine
# INPUT_NAME := SCCHP_one_eighth_0.4_coarse_inverse
# INPUT_NAME := SCCHP_IGA
# INPUT_NAME := APCOM
# INPUT_NAME := APCOM_coarse
# INPUT_NAME := FPWH_linear_SIGA
INPUT_NAME := FPWH_nonlinear_SIGA
# INPUT_NAME := FPWH_linear_IGA
# INPUT_NAME := FPWH_nonlinear_IGA
# INPUT_NAME := paper_hole

# 出力ディレクトリをインプット名から自動生成
OUTPUT_DIR := output_$(INPUT_NAME)

NUMACTL := $(shell numactl --hardware > /dev/null 2>&1 && echo numactl --localalloc || echo "")
PERF_STAT := $(shell perf --version > /dev/null 2>&1 && echo perf stat -dd || echo "")
PERF_RECORD := $(shell perf --version > /dev/null 2>&1 && echo perf record || echo "")
STDBUF := $(shell which stdbuf > /dev/null 2>&1 && echo stdbuf -oL || echo "")
TEE := $(shell which tee > /dev/null 2>&1 && echo tee || echo "")

COMMANDS1 :=
COMMANDS2 :=

override PERF_MODE = 0 # 0: stat, 1: record

PERF_MODE_STRIPPED := $(strip $(PERF_MODE))
ifeq ($(PERF_MODE_STRIPPED),0)
    $(info Perf mode: stat)
    COMMANDS1 := $(PERF_STAT) $(NUMACTL) $(STDBUF)
    COMMANDS2 := | $(TEE) log.txt
else
    $(info Perf mode: record)
    COMMANDS1 := $(PERF_RECORD) $(NUMACTL)
    COMMANDS2 := && perf report --stdio -i ./analysis/$(OUTPUT_DIR)/perf.data > ./analysis/$(OUTPUT_DIR)/perf_report.txt && head -25 ./analysis/$(OUTPUT_DIR)/perf_report.txt
endif

# compile
compile:
	cd ./src && make -j$(nproc) -f Make_src

# compile
compile_optimized:
	cd ./src_fast && ./build.sh

linear_IGA: compile rm mkdir_output
	cd ./analysis/material && ./cp.sh ./option_IGA_e.ini
	cd ./analysis/$(OUTPUT_DIR) && . ../setenv.sh && $(COMMANDS1) ../../src/$(PROGRAM_NAME).x ../input/$(INPUT_NAME)/input.txt ./option_IGA_e.ini $(COMMANDS2)

nonlinear_IGA: compile rm mkdir_output
	cd ./analysis/material && ./cp.sh ./option_IGA_ep.ini
	cd ./analysis/$(OUTPUT_DIR) && . ../setenv.sh && $(COMMANDS1) ../../src/$(PROGRAM_NAME).x ../input/$(INPUT_NAME)/input.txt ./option_IGA_ep.ini $(COMMANDS2)

linear_SIGA: compile rm mkdir_output
	cd ./analysis/material && ./cp.sh ./option_SIGA_e.ini
	cd ./analysis/$(OUTPUT_DIR) && . ../setenv.sh && $(COMMANDS1) ../../src/$(PROGRAM_NAME).x ../input/$(INPUT_NAME)/input_glo.txt ../input/$(INPUT_NAME)/input_loc.txt ./option_SIGA_e.ini $(COMMANDS2)

linear_SIGA: compile_optimized rm mkdir_output
	cd ./analysis/material && ./cp.sh ./option_SIGA_e.ini
	cd ./analysis/$(OUTPUT_DIR) && . ../setenv.sh && $(COMMANDS1) ../../src_fast/$(PROGRAM_NAME).x ../input/$(INPUT_NAME)/input_glo.txt ../input/$(INPUT_NAME)/input_loc.txt ./option_SIGA_e.ini $(COMMANDS2)

# nonlinear_SIGA: compile rm mkdir_output
# 	cd ./analysis/material && ./cp.sh ./option_SIGA_ep.ini
# 	cd ./analysis/$(OUTPUT_DIR) && . ../setenv.sh && $(COMMANDS1) ../../src/$(PROGRAM_NAME).x ../input/$(INPUT_NAME)/input_glo.txt ../input/$(INPUT_NAME)/input_loc.txt ./option_SIGA_ep.ini $(COMMANDS2)

nonlinear_SIGA: compile_optimized rm mkdir_output
	cd ./analysis/material && ./cp.sh ./option_SIGA_ep.ini
	cd ./analysis/$(OUTPUT_DIR) && . ../setenv.sh && $(COMMANDS1) ../../src_fast/$(PROGRAM_NAME).x ../input/$(INPUT_NAME)/input_glo.txt ../input/$(INPUT_NAME)/input_loc.txt ./option_SIGA_ep.ini $(COMMANDS2)

nonlinear_APCOM_SIGA: compile rm mkdir_output
	cd ./analysis/material && ./cp.sh ./option_APCOM_SIGA_ep.ini
	cd ./analysis/$(OUTPUT_DIR) && . ../setenv.sh && $(COMMANDS1) ../../src/$(PROGRAM_NAME).x ../input/$(INPUT_NAME)/input_glo.txt ../input/$(INPUT_NAME)/input_loc.txt ./option_APCOM_SIGA_ep.ini $(COMMANDS2)

APCOM_SIGA_fine1_0.8_ep_linear_10gp: compile_optimized rm mkdir_output
	cd ./analysis/material && ./cp.sh ./option_APCOM_SIGA_ep.ini
# 	cd ./analysis/$(OUTPUT_DIR) && . ../setenv.sh && $(COMMANDS1) ../../src_fast/$(PROGRAM_NAME).x ../input/APCOM_glo_fine1_0.8.txt ../input/APCOM_loc_fine1_0.8.txt ./option_APCOM_SIGA_ep.ini $(COMMANDS2)
	cd ./analysis/$(OUTPUT_DIR) && . ../setenv.sh && $(COMMANDS1) ../../src_fast/$(PROGRAM_NAME).x ../input/APCOM_glo_fine1_0.8_v2.txt ../input/APCOM_loc_fine1_0.8.txt ./option_APCOM_SIGA_ep.ini $(COMMANDS2)

# SIGA, consistent integration, 200MPa, 10gp
paperCrack_SIGA_1.0_e_200_consistentInt: compile_optimized rm mkdir_output
	cd ./analysis/material && ./cp.sh ./option_APCOM_SIGA_e.ini
	cd ./analysis/$(OUTPUT_DIR) && . ../setenv.sh && $(COMMANDS1) ../../src_fast/$(PROGRAM_NAME).x ../input/APCOM_glo_fine1_1.0_v2.txt ../input/APCOM_loc_fine1_1.0.txt ./option_APCOM_SIGA_e.ini $(COMMANDS2)

# SIGA, cubic blending, 200MPa, 10gp
paperCrack_SIGA_1.0_e_200_cubic: compile_optimized rm mkdir_output
	cd ./analysis/material && ./cp.sh ./option_APCOM_SIGA_e.ini
	cd ./analysis/$(OUTPUT_DIR) && . ../setenv.sh && $(COMMANDS1) ../../src_fast/$(PROGRAM_NAME).x ../input/APCOM_glo_fine1_1.0_v2.txt ../input/APCOM_loc_fine1_1.0.txt ./option_APCOM_SIGA_e.ini $(COMMANDS2)

# for paraview
view_0:
	cd ./analysis/$(OUTPUT_DIR) && paraview global_patch.xmf2 global_patch_boundary_line.xmf2 global_patch_control_point.xmf2

view_1:
	cd ./analysis/$(OUTPUT_DIR) && paraview global_patch.xmf2 global_patch_boundary_line.xmf2 global_patch_control_point.xmf2 \
	local_patch.xmf2 local_patch_boundary_line.xmf2 local_patch_control_point.xmf2

view_2:
	cd ./analysis/$(OUTPUT_DIR) && paraview global_patch.xmf2 global_patch_boundary_line.xmf2 global_patch_control_point.xmf2 \
	deformed_global_patch.xmf2 deformed_global_patch_boundary_line.xmf2

view_3:
	cd ./analysis/$(OUTPUT_DIR) && paraview global_patch.xmf2 global_patch_boundary_line.xmf2 global_patch_control_point.xmf2 \
	local_patch.xmf2 local_patch_boundary_line.xmf2 local_patch_control_point.xmf2 \
	deformed_global_patch.xmf2 deformed_global_patch_boundary_line.xmf2 \
	deformed_local_patch.xmf2 deformed_local_patch_boundary_line.xmf2

# mkdir
mkdir_output:
	cd ./analysis && mkdir -p $(OUTPUT_DIR)
	cd ./analysis/$(OUTPUT_DIR) && mkdir -p bin

# rm
rm:
	cd ./analysis && rm -rf $(OUTPUT_DIR) && mkdir -p $(OUTPUT_DIR)/bin

# clean
clean: rm
	rm -f ./src/*.x
	rm -f ./src/*.o
	rm -f ./src/*.a
	rm -f ./src/*.d
	rm -f ./src/*.tmp
	rm -f ./src_fast/src/*.x
	rm -f ./src_fast/src/*.o
	rm -f ./src_fast/src/*.a
	rm -f ./src_fast/src/*.d
	rm -f ./src_fast/src/*.tmp
	rm -f ./src_fast/*.x