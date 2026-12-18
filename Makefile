# Kiste. KPP-generated files live under build/gen. Never clean input data.
FC = gfortran
PYTHON ?= $(if $(wildcard $(HOME)/.venvs/science/bin/python),$(HOME)/.venvs/science/bin/python,python3)
KPP_HOME ?= $(if $(shell command -v kpp),$(abspath $(dir $(shell command -v kpp))/..),$(HOME)/Programs/KPP)
export KPP_HOME
BUILD = build
GEN = $(BUILD)/gen
FFLAGS = -O1 -frecursive
COMPILE = $(FC) $(FFLAGS) -cpp -DKISTE -J$(BUILD) -I$(BUILD) -ffree-line-length-none
KERNEL = mcm_Precision mcm_Parameters mcm_Global mcm_Monitor mcm_Util mcm_Function \
         mcm_JacobianSP mcm_Jacobian mcm_LinearAlgebra constants_mcm mcm_Rates mechanism_indices
BOX = chemistry peroxy_balance chamber_physics mcm_Integrator experiment diagnostics simulation sensitivity
OBJ = $(addprefix $(BUILD)/,$(addsuffix .o,$(KERNEL) $(BOX)))
MODEL ?= lim2
# Default to LIM1 and both LIM2 variants for a study. Explicit MODEL also
# accepts a space-separated list of namelist files or preset names.
STUDIES = $(if $(filter file,$(origin MODEL)),lim1 lim2 lim2_rcc,$(MODEL))
CONFIG ?= config/novelli.yaml
OUT ?= results
JOBS ?= 2
.PHONY: all run compare leuven study controls rates list species check test debug clean demo plots bundle
.PHONY: campaign reports convergence pack-results forcing verify-campaign bulk-check
.PHONY: paper paper-runs paper-assets check-paper effects check-effects lim2-compare budgets explorer m3-compare case-i-compare audit-case-i
all: $(BUILD)/kiste

$(GEN)/.ready: model/mcm_latest_export.eqn model/kiste.eqn model/kiste.kpp tools/prepare_mechanism.py tools/generate.py
	$(PYTHON) tools/generate.py $(GEN)
	touch $@

$(BUILD)/%.o: src/%.f90 $(GEN)/.ready
	$(COMPILE) -c $< -o $@

# Generated kernels use the extended mechanism. Only the integrator in src/
# has the optional two chamber callbacks.
$(addprefix $(BUILD)/,$(addsuffix .o,$(filter-out constants_mcm,$(KERNEL)))): $(BUILD)/%.o: $(GEN)/.ready
	$(COMPILE) -c $(GEN)/$*.f90 -o $@

B = $(BUILD)
$(B)/mcm_Parameters.o: $(B)/mcm_Precision.o
$(B)/mcm_Global.o $(B)/mcm_Function.o $(B)/mechanism_indices.o: $(B)/mcm_Parameters.o
$(B)/constants_mcm.o: $(B)/mcm_Global.o
$(B)/mcm_Rates.o: $(B)/constants_mcm.o
$(B)/mcm_Util.o: $(B)/mcm_Global.o $(B)/mcm_Monitor.o
$(B)/mcm_Jacobian.o $(B)/mcm_LinearAlgebra.o: $(B)/mcm_Parameters.o $(B)/mcm_JacobianSP.o
$(B)/chemistry.o: $(B)/mcm_Rates.o $(B)/mechanism_indices.o
$(B)/chamber_physics.o: $(B)/mcm_Function.o $(B)/mcm_Jacobian.o $(B)/mechanism_indices.o
$(B)/mcm_Integrator.o: $(B)/chamber_physics.o $(B)/mcm_Rates.o $(B)/mcm_LinearAlgebra.o $(B)/mcm_Util.o
$(B)/experiment.o: $(B)/chemistry.o $(B)/mcm_Monitor.o $(B)/chamber_physics.o
$(B)/peroxy_balance.o: $(B)/chemistry.o
$(B)/diagnostics.o: $(B)/experiment.o $(B)/chamber_physics.o $(B)/peroxy_balance.o
$(B)/simulation.o: $(B)/diagnostics.o $(B)/mcm_Integrator.o
$(B)/sensitivity.o: $(B)/simulation.o
$(B)/main.o: $(B)/sensitivity.o
$(B)/kiste: $(OBJ) $(B)/main.o
	$(FC) $(FFLAGS) $^ -o $@
$(B)/bulk_scan: src/bulk_scan.f90 $(OBJ)
	$(COMPILE) $^ -o $@
$(B)/reaction_budget: src/reaction_budget.f90 $(OBJ)
	$(COMPILE) $^ -o $@

run: all
	$(PYTHON) kiste.py --exe $(BUILD)/kiste --config "$(CONFIG)" --out "$(OUT)/run" --models $(MODEL) --jobs $(JOBS)
compare: all
	$(PYTHON) kiste.py --exe $(BUILD)/kiste --config "$(CONFIG)" --out "$(OUT)/compare" --jobs $(JOBS)
leuven: all
	$(PYTHON) kiste.py --exe $(BUILD)/kiste --config "$(CONFIG)" --out "$(OUT)/leuven" --jobs $(JOBS) --models m2 m3 lim1 lim2_rcc lim2
lim2-compare: all
	$(CHAMBER) --config "$(CONFIG)" --out "$(OUT)/lim2_compare" --models m2 m3 lim1 lim2-rcc lim2-ucc
study: all
	$(PYTHON) kiste.py --exe $(BUILD)/kiste --config "$(CONFIG)" --out "$(OUT)/study" --study $(STUDIES) --jobs $(JOBS)
controls: all
	$(PYTHON) kiste.py --exe $(BUILD)/kiste --config "$(CONFIG)" --out "$(OUT)/assumptions" --jobs $(JOBS) --models lim2 constant_c1 constant_c4 native_ratio
rates: all
	@$(BUILD)/kiste "$(or $(wildcard $(MODEL)),$(wildcard models/$(MODEL)),models/$(MODEL).nml)"
list:
	@$(PYTHON) kiste.py --list-models
species: all
	@$(BUILD)/kiste --list-species | sort
plots:
	$(PYTHON) kiste.py --replot "$(OUT)/study"
reports:
	$(PYTHON) study_report.py --out "$(OUT)" $(if $(TIER2),--tier2 "$(TIER2)")
convergence: all
	$(PYTHON) -m tools.convergence --exe $(BUILD)/kiste --out "$(OUT)"
bulk-check: $(B)/bulk_scan
	mkdir -p "$(OUT)"
	$(B)/bulk_scan $(addprefix models/,mcm.nml novelli_mcm.nml m1.nml m2.nml m3.nml lim1.nml lim2.nml) > "$(OUT)/bulk_rates.csv"
forcing: all
	$(PYTHON) -m tools.forcing_trials --exe $(BUILD)/kiste --out "$(OUT)" --jobs $(JOBS)
pack-results:
	$(PYTHON) -m tools.bundle_results --out "$(OUT)"
verify-campaign:
	$(PYTHON) -m tools.verify_campaign --out "$(OUT)"
# Fixed study design for the two cross-run reports. Individual targets
# above and the Python CLI accept changes to mechanisms and forcing.
CHAMBER = $(PYTHON) kiste.py --exe $(BUILD)/kiste --jobs $(JOBS)
# The paper uses the standard runs plus an independent loss budget and a
# repeat of all 115 perturbations with the nominal instead of inferred doses.
paper-runs: all
	$(CHAMBER) --out "$(OUT)/peroxy_fates" --no-plots --models mcm novelli_mcm m0 m1 m2 m3 lim1 lim2 lim2_rcc caltech tier2_branching \
	    --species ISOPAO2 ISOPBO2 CISOPAO2 ISOPCO2 ISOPDO2 CISOPCO2 NO3 NO HO2 ISOP34O2
	$(CHAMBER) --out "$(OUT)/nominal_sensitivity" --no-plots --doses logged --models lim1 lim2 lim2_rcc lim2_fig3 --study lim1 lim2 lim2_rcc
	$(CHAMBER) --out "$(OUT)/nominal_controls" --no-plots --doses logged --models lim2 constant_c1 constant_c4 native_ratio
	$(PYTHON) -m tools.peroxy_fates --out "$(OUT)"
	$(PYTHON) -m tools.channel_budget --out "$(OUT)"
	$(MAKE) budgets
	$(PYTHON) -m tools.verify_campaign --out "$(OUT)" --paper

budgets: $(B)/reaction_budget
	$(PYTHON) -m tools.reaction_budget --out "$(OUT)" --exe $(B)/reaction_budget --jobs $(JOBS)

# M3 with only the Case II k(T), K(T) pair replaced. Keep direct products.
M3_CHECK = $(CHAMBER) --no-plots --models m3 m3_case2_ucc m3_case2_rcc lim2-ucc lim2-rcc
m3-compare: all
	$(M3_CHECK) --out "$(OUT)/m3_case/study"
	$(M3_CHECK) --doses logged --out "$(OUT)/m3_case/logged"
	$(M3_CHECK) --config config/novelli_18.yaml --out "$(OUT)/m3_case/day18"
	$(M3_CHECK) --config config/novelli_19.yaml --out "$(OUT)/m3_case/day19"
	$(PYTHON) -m tools.m3_diagnostic --out "$(OUT)"

# Separate the 298 K Case I inputs on fixed UCC and RCC backgrounds.
audit-case-i:
	$(PYTHON) -m tools.audit_case_i $(if $(JEREMY),"$(JEREMY)")
	$(PYTHON) -m tools.case_i_geometry $(if $(JEREMY),"$(JEREMY)")
case-i-compare: m3-compare
	$(PYTHON) -m tools.case_i --exe $(BUILD)/kiste --out "$(OUT)" --jobs $(JOBS)

# Matched factorial runs and attribution. Raw EDF files stay local.
effects: case-i-compare
	$(PYTHON) -m tools.run_effects --exe $(BUILD)/kiste --out "$(OUT)/effects" --jobs $(JOBS)
	$(PYTHON) -m tools.chamber_grid --exe $(BUILD)/kiste --out "$(OUT)/effects" --jobs $(JOBS)
	$(PYTHON) -m tools.chamber_grid --exe $(BUILD)/kiste --out "$(OUT)/effects" --jobs $(JOBS) --previous
	$(PYTHON) -m tools.effect_analysis --out "$(OUT)"
check-effects:
	$(PYTHON) -m tools.effect_analysis --out "$(OUT)" --check

# Reference edition. Typesetting only needs the checked-in TeX files and
# figure PDFs. The aggregate CSV files suffice to regenerate the assets.
explorer:
	$(PYTHON) -m tools.effect_view
paper-assets: explorer
	$(PYTHON) -m tools.paper_assets
check-paper:
	$(PYTHON) -m tools.paper_assets --check
	$(PYTHON) -m tools.effect_view --check
paper:
	mkdir -p "$(BUILD)/paper"
	cd report && latexmk -pdf -halt-on-error -interaction=nonstopmode -outdir="$(abspath $(BUILD)/paper)" kiste.tex
	cp "$(BUILD)/paper/kiste.pdf" report/kiste.pdf
	$(PYTHON) -m tools.pack_paper

campaign: all
	$(CHAMBER) --out "$(OUT)/study" --study lim1 lim2 lim2_rcc
	$(CHAMBER) --out "$(OUT)/leuven" --models m2 m3 lim1 lim2_rcc lim2
	$(CHAMBER) --out "$(OUT)/assumptions" --models lim2 constant_c1 constant_c4 native_ratio
	$(CHAMBER) --out "$(OUT)/logged" --models mcm novelli_mcm m0 m1 m2 m3 lim1 lim2 lim2_rcc caltech tier2_branching m0_normalized --doses logged
	$(CHAMBER) --out "$(OUT)/tier2" --models mcm lim1 tier2_branching caltech m3 lim2 --doses tier2
	$(CHAMBER) --out "$(OUT)/day18" --config config/novelli_18.yaml
	$(CHAMBER) --out "$(OUT)/day19" --config config/novelli_19.yaml
	$(CHAMBER) --out "$(OUT)/compare"
	$(CHAMBER) --out "$(OUT)/example/run" --config config/example.yaml
	$(MAKE) forcing
	$(MAKE) convergence
	$(MAKE) bulk-check
	$(MAKE) reports
	$(MAKE) verify-campaign
bundle: all
	$(PYTHON) tools/bundle.py $(BUILD) "$(OUT)"
$(B)/test_chemistry: tests/test_chemistry.f90 $(OBJ)
	$(COMPILE) $^ -o $@
# Compare the extended 'mcm' selection with the separately compiled,
# original KPP source, including every individual reaction flux.
OLD = $(addprefix src/,mcm_Precision.f90 mcm_Parameters.f90 mcm_Global.f90 mcm_Monitor.f90 constants_mcm.f90 mcm_Function.f90 mcm_Rates.f90)
$(B)/reference: $(OLD) tests/reference.f90
	mkdir -p $(B)/original
	cd $(B)/original && $(FC) -O0 -frecursive -ffree-line-length-none -cpp $(abspath $^) -o $(abspath $@)
$(B)/current: tests/reference.f90 $(OBJ)
	$(COMPILE) $^ -o $@
check test: $(B)/kiste $(B)/test_chemistry $(B)/reference $(B)/current $(B)/bulk_scan
	$(B)/test_chemistry
	KISTE_EXE=$(B)/kiste $(PYTHON) -m unittest discover -s tests -v
debug:
	$(MAKE) BUILD=build-debug FFLAGS="-O0 -g -frecursive -fcheck=all -ffpe-trap=invalid,zero,overflow -fbacktrace" check
demo:
	mkdir -p build/demo
	cp src/mcm_*.f90 src/constants_mcm.f90 model/Makefile_mcm build/demo
	$(MAKE) -C build/demo -f Makefile_mcm
	cd build/demo && ./mcm.exe
clean:
	rm -rf build build-debug
