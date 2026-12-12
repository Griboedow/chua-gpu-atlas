"""Hash or verify the published refinement, its code, and prior evidence inputs."""
import argparse
import ast
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess

ROOT=Path(__file__).resolve().parents[1]
SCRIPTS='''audit_refined_chua_atlas bridge_chua_itineraries build_chua_family_registry
check_chua_event_map check_fast_flights check_sheet_interpolation chua_basin_capture
chua_event_map chua_fast_flights chua_overlap_basins chua_branch_relations
export_refined_chua_atlas extend_chua_adding manifest_refined_chua_atlas plot_refined_chua_atlas plot_chua_family_gallery
refine_chua_adding_check refine_chua_satellites refine_chua_sheets scan_chua_offcenter
select_chua_offcenter verify_chua_offcenter verify_four_chua_cycles
refine_readme_layers refine_readme_thin_intervals plot_readme_layers
scan_chua_slope_plane check_chua_slope_plane plot_chua_slope_plane
scan_chua_slope_volumes check_chua_slope_volumes plot_chua_slope_volumes build_chua_slope_volume_viewer
continue_chua_slope_families check_chua_slope_families map_chua_slope_coexistence plot_chua_slope_families
resolve_chua_overlap_geometry check_chua_overlap_geometry plot_chua_overlap_geometry
predict_chua_layers chua_precision_flights check_chua_precision_flights verify_chua_layer_predictions
audit_chua_layer_predictions describe_chua_layer_words analyze_chua_prediction_evidence
estimate_chua_homoclinic_tangency plot_chua_layer_predictions
chua_interval_map chua_interval_connection certify_chua_saddle
certify_chua_homoclinic_tangency locate_chua_homoclinic_tangency
check_chua_interval_derivatives check_chua_global_connection plot_chua_infinity
audit_chua_coexistence check_chua_formal plot_chua_proof_audit
certify_chua_coexisting_cycles certify_chua_hidden_cycle study_chua_stability
check_chua_accessibility prepare_chua_accessibility probe_chua_accessibility
check_chua_stability_prediction study_chua_circuit_constraints plot_chua_accessibility
refine_chua_slope_atlases check_chua_slope_refinement study_chua_slope_grazing
check_chua_slope_branches plot_chua_slope_refinement
derive_chua_global_sector study_chua_hidden_boundary certify_chua_basin_saddle
check_chua_hidden_boundary check_chua_storage_formal plot_chua_hidden_boundary
certify_chua_basin_separator check_chua_basin_proof audit_chua_local_results plot_chua_local_results
chua_research_followup predict_chua_slope_sheets study_chua_trigger certify_chua_trigger finalize_chua_trigger
search_chua_hidden_tangencies check_chua_followup check_chua_hidden_candidates certify_chua_hidden_neighborhoods
chua_lobe_map chua_interval_lobe study_chua_hidden_lobes locate_chua_hidden_connections refine_chua_hidden_connection
certify_chua_hidden_tangency check_chua_hidden_tangency analyze_chua_followup audit_chua_followup plot_chua_followup review_chua_followup check_chua_schema
certify_chua_coexistence_box study_chua_excitation_plane extend_chua_slope_predictions
check_chua_extended_predictions study_chua_coexistence_tolerances plot_chua_extended_studies review_chua_extended_studies check_chua_coexistence_box derive_chua_pulse_limit
chua_knot_diagrams reconstruct_chua_knot_orbits analyze_chua_knots check_chua_knot_sampling review_chua_knots plot_chua_knots
render_chua_layer_cards encode_chua_layer_media
study_chua_return_geometry refine_chua_transient_maxima study_chua_companion_saddles
analyze_chua_return_geometry check_chua_return_geometry check_chua_gain_metric
extend_chua_return_tests sample_chua_return_normal_form check_chua_new_return_orbits
review_chua_return_geometry plot_chua_return_geometry
test_chua_return_families audit_chua_return_families analyze_chua_return_families
review_chua_return_families plot_chua_return_families
chua_block_return test_chua_nested_returns audit_chua_nested_returns analyze_chua_nested_returns
sample_chua_nested_returns review_chua_nested_returns plot_chua_nested_returns
chua_link_diagrams study_chua_linked_attractors review_chua_linked_attractors plot_chua_linked_attractors
search_chua_links chua_link_invariants chua_link_bracket compare_chua_joint_jones
probe_chua_knotted_daughters certify_chua_link_witnesses review_chua_link_search
plot_chua_link_search audit_chua_link_algorithms
certify_chua_knot chua_fold_passage chua_fiber_switching chua_voltage_reconstruction
chua_global_relaxation predict_chua_symmetry_dc check_chua_symmetry_dc
predict_chua_diode_spectrum check_chua_diode_spectrum predict_chua_fold_delay check_chua_fold_delay
predict_chua_section_delay check_chua_section_delay'''.split()


def digest(path):
    raw=path.read_bytes()
    if path.suffix in ['.py','.cl','.txt','.md','.json','.html','.csv','.js','.cjs','.svg','.lean','.toml','.yml','.ps1','.log','.cff'] or path.name == 'lean-toolchain':
        raw=raw.replace(b'\r\n',b'\n')
    return hashlib.sha256(raw).hexdigest()


def code_dependencies():
    pending=[ROOT/'research'/(name+'.py') for name in SCRIPTS];found=set()
    while pending:
        path=pending.pop()
        if path in found:continue
        found.add(path)
        for node in ast.walk(ast.parse(path.read_text(encoding='utf-8'))):
            names=[a.name for a in node.names] if isinstance(node,ast.Import) else [node.module] if isinstance(node,ast.ImportFrom) and node.module else []
            for name in names:
                for folder in [ROOT,ROOT/'research']:
                    local=folder/(name.split('.')[0]+'.py')
                    if local.exists():pending.append(local)
    return found | {ROOT/'kernels.cl',ROOT/'requirements.txt'}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args();out=ROOT/'results/chua-layer-atlas';manifest=out/'manifest.json'
    if args.check:
        data=json.loads(manifest.read_text());bad=[]
        for path,expected in data['sha256'].items():
            if not (ROOT/path).is_file() or digest(ROOT/path)!=expected:bad.append(path)
        if bad:raise SystemExit('Checksum mismatch: '+', '.join(bad))
        print('Verified',len(data['sha256']),'published, code, and input hashes');return
    paths=code_dependencies() | {p for p in out.iterdir() if p.is_file() and p!=manifest}
    paths.update(p for p in (out/'readme-layer-view').rglob('*') if p.is_file())
    paths.update(p for p in (ROOT/'results/chua-slope-plane').iterdir() if p.is_file())
    paths.update(p for p in (ROOT/'results/chua-slope-volumes').iterdir() if p.is_file())
    paths.update(p for p in (ROOT/'results/chua-slope-families').iterdir() if p.is_file())
    paths.update(p for p in (ROOT/'results/chua-overlap-geometry').iterdir() if p.is_file())
    paths.update(p for p in (ROOT/'results/chua-layer-prediction').iterdir() if p.is_file())
    paths.update(p for p in (ROOT/'results/chua-layer-infinity').iterdir() if p.is_file())
    paths.update(p for p in (ROOT/'results/chua-proof-audit').iterdir() if p.is_file())
    paths.update(p for p in (ROOT/'results/chua-accessibility').iterdir() if p.is_file())
    paths.update(p for p in (ROOT/'results/chua-slope-refinement').iterdir() if p.is_file())
    paths.update(p for p in (ROOT/'results/chua-hidden-boundary').iterdir() if p.is_file())
    paths.update(p for p in (ROOT/'results/chua-basin-proof').iterdir() if p.is_file())
    paths.update(p for p in (ROOT/'results/chua-followup').rglob('*') if p.is_file())
    paths.update((ROOT/'docs/assets').glob('chua-followup-*.png'))
    paths.update((ROOT/'docs/assets').glob('chua-extended-*.png'))
    paths.update(p for p in (ROOT/'results/chua-knot-atlas').rglob('*') if p.is_file())
    paths.update(p for p in (ROOT/'results/chua-layer-cards').rglob('*') if p.is_file())
    paths.update(p for p in (ROOT/'results/chua-return-geometry').rglob('*') if p.is_file())
    paths.update((ROOT/'docs/assets').glob('chua-return-*.png'))
    paths.add(ROOT/'docs/chua-return-geometry.md')
    paths.update(p for p in (ROOT/'results/chua-return-families').rglob('*') if p.is_file())
    paths.add(ROOT/'docs/chua-return-families.md')
    paths.update(p for p in (ROOT/'results/chua-nested-returns').rglob('*') if p.is_file())
    paths.add(ROOT/'docs/chua-nested-returns.md')
    paths.update((ROOT/'docs/assets').glob('chua-nested-returns-*.png'))
    paths.update(p for p in (ROOT/'results/chua-linked-attractors').rglob('*') if p.is_file())
    paths.add(ROOT/'docs/chua-linked-attractors.md')
    paths.update((ROOT/'docs/assets').glob('chua-linked-attractors-*.png'))
    paths.update(p for p in (ROOT/'results/chua-link-search').rglob('*') if p.is_file())
    paths.add(ROOT/'docs/chua-link-search.md')
    paths.add(ROOT/'research/chua_link_search_viewer.html')
    paths.update((ROOT/'docs/assets').glob('chua-link-search-*.png'))
    paths.update((ROOT/'docs/assets/chua-layer-cards').glob('*.png'))
    paths.update(ROOT/p for p in ['docs/assets/chua-layer-cards.gif','docs/assets/chua-layer-cards.webp',
                                'docs/assets/chua-layer-cards.mp4','docs/chua-layer-cards.md'])
    paths.update((ROOT/'docs/assets').glob('chua-knots-*.png'))
    paths.update(ROOT/p for p in ['docs/chua-knot-atlas.md','requirements-knots.txt'])
    paths.update(ROOT/p for p in ['docs/chua-excitation-robustness-prediction.md','requirements-excitation.txt'])
    paths.update(ROOT/p for p in ['docs/chua-prediction-and-hidden-coexistence.md','docs/chua-hidden-infinity-certificate.md','docs/chua-review-guide.md','docs/terminology.md','AGENTS.md'])
    paths.update(ROOT/p for p in ['docs/chua-basin-and-coexistence.md',
        'docs/assets/chua-basin-proof.png','docs/assets/chua-coexistence-localization.png'])
    paths.add(ROOT/'docs/chua-hidden-boundary.md')
    paths.update(ROOT/'docs/assets'/name for name in ['chua-global-sector.png',
        'chua-basin-saddle.png','chua-linear-contact.png'])
    paths.add(ROOT/'docs/chua-slope-refinement.md')
    paths.update(ROOT/'docs/assets'/name for name in ['chua-slope-refined-volumes.png',
        'chua-slope-refined-sections.png','chua-slope-grazing-law.png'])
    paths.update(ROOT/p for p in ['docs/chua-accessibility.md','docs/assets/chua-accessibility.png',
        'docs/assets/chua-four-cycle-certificate.png','docs/assets/chua-circuit-accessibility.png'])
    paths.update(p for p in (ROOT/'formal').glob('*') if p.is_file() and p.name != '.gitignore')
    paths.update((ROOT/'formal/ChuaProof').glob('*.lean'))
    paths.update(ROOT/p for p in ['docs/chua-coexistence-audit.md','docs/assets/chua-proof-audit.png','research/check_chua_formal_local.ps1'])
    paths.update(ROOT/p for p in ['requirements-certificate.txt','docs/chua-infinity-certificate.md','docs/research-guide.md','docs/README.md','research/README.md'])
    paths.update((ROOT/'docs/assets').glob('chua-infinity-*.png'))
    paths.add(ROOT/'requirements-precision.txt')
    paths.add(ROOT/'docs/chua-layer-prediction.md')
    paths.update((ROOT/'docs/assets').glob('chua-layer-prediction-*.png'))
    paths.add(ROOT/'docs/assets/chua-layer-motion-description.png')
    paths.add(ROOT/'docs/assets/chua-layer-predicted-motions.png')
    paths.add(ROOT/'research/check_chua_slope_volume_viewer.cjs')
    paths.add(ROOT/'research/check_chua_overlap_guide.cjs')
    paths.update([ROOT/'README.md',ROOT/'docs/chua-refined-atlas.md',ROOT/'docs/chua-layer-census.md'])
    paths.add(ROOT/'docs/chua-family-gallery.md')
    paths.add(ROOT/'docs/chua-slope-plane.md')
    paths.add(ROOT/'docs/chua-slope-volumes.md')
    paths.add(ROOT/'docs/chua-slope-families.md')
    paths.add(ROOT/'docs/chua-overlap-geometry.md')
    paths.add(ROOT/'results/README.md')
    paths.update((ROOT/'docs/assets').glob('chua-overlap-*.png'))
    paths.update((ROOT/'docs/assets/chua-families').glob('*.png'))
    paths.update(ROOT/'docs/assets'/name for name in ['chua-refined-atlas.png','chua-refined-adding.png','chua-four-cycle-overlap.png'])
    paths.update(ROOT/'docs/assets'/name for name in ['chua-readme-layers.gif','chua-readme-layers-poster.png','chua-readme-layer-zoom.png'])
    paths.update(ROOT/'docs/assets'/name for name in ['chua-slope-plane.png','chua-slope-peak-patterns.png'])
    paths.update(ROOT/'docs/assets'/name for name in ['chua-slope-volumes.png','chua-slope-volumes-interior.png','chua-slope-volume-sections.png','chua-slope-volumes.gif'])
    paths.update(ROOT/'docs/assets'/name for name in ['chua-slope-family-sheets.png','chua-slope-family-sheets.gif','chua-slope-coexistence.png','chua-slope-basin-sensitivity.png','chua-slope-itinerary-change.png'])
    paths.update(ROOT/'results/chua-layer-census'/name for name in ['family-edges.json','census-analysis.json','cycles.json','cycles-extra.json',
        'adding-cycles.json','second-surfaces.json','second-boundaries.json','atlas-comparison.npz'])
    paths.add(ROOT/'results/chua-layers/extended.json')
    circuit_reports = ['chua-saddle-residence', 'chua-saddle-period', 'chua-precharge', 'chua-explicit-hidden']
    paths.update(ROOT/'docs'/(name + '.md') for name in circuit_reports)
    for name in [*circuit_reports, 'chua-residence-noise']:
        paths.update(p for p in (ROOT/'results'/name).rglob('*') if p.is_file())
    for pattern in ['observed_saddle*.py', 'chua_saddle_period*.py', 'chua_precharge*.py', 'explicit_hidden*.py', 'chua_residence_noise.py']:
        paths.update((ROOT/'research').glob(pattern))
    for name in ['chua-link-certificate', 'chua-fold-passage', 'chua-fiber-switching', 'chua-voltage-reconstruction',
                 'chua-global-relaxation', 'chua-symmetry-dc', 'chua-diode-spectrum', 'chua-dynamic-fold']:
        paths.add(ROOT/'docs'/(name + '.md'))
        paths.update(p for p in (ROOT/'results'/name).rglob('*') if p.is_file())
    paths.update(ROOT/p for p in ['results/chua-scaling/cpu-2198-aligned.npz', 'results/chua-scaling/fiber-probe.json',
                                  'results/chua-scaling/scout.npz', 'results/original/classic_scan.json',
                                  'docs/chua-scaling-structure.md', 'docs/chua-scaling-research.md', 'docs/chua-layer-bifurcations.md'])
    paths.add(ROOT/'CITATION.cff')
    # Include the branch solver, its published tests and the survey modules.
    # Limit discovery to tracked files so that local runs and compiled helpers
    # never enter the manifest. Stage new files before regenerating it.
    sources = [
        'docs/*.md', 'data/illustrations/README.md', 'survey/',
        'research/chua_layer_atlas/', 'research/chua_word_prediction/',
        'research/chua_genealogy/', 'research/chua_signal/', 'research/chua_lab/',
        'research/chua_census/', 'results/chua-genealogy/', 'results/chua-signal/',
        'results/chua-lab/', 'results/chua-census/', 'results/chua-contrast/',
        'results/chua-design/', 'results/chua-robust/', 'results/chua-width/',
        'results/README.md', 'research/README.md',
        'research/chua_global/', 'results/chua-global/', 'results/chua-global-width/',
        'research/chua_classical/', 'results/chua-classical/',
        'research/chua_last_cards/', 'results/chua-last-cards/',
        'research/chua_doubled/', 'results/chua-doubled/',
        'results/chua-torus/', 'results/chua-torus-twist/',
        'research/chua_torus_saddle/', 'results/chua-torus-saddle/',
        'research/chua_torus_width/', 'results/chua-torus-width/',
        'research/chua_torus_windows/', 'results/chua-torus-windows/',
        'research/chua_torus_geometry/', 'results/chua-torus-geometry/',
        'research/chua_torus_diagrams/', 'results/chua-torus-diagrams/',
        'research/chua_torus_order/', 'results/chua-torus-order/',
        'research/chua_torus_coexistence/', 'results/chua-torus-coexistence/',
        'research/chua_growth/', 'results/chua-growth/',
        'research/chua_computable/', 'results/chua-computable/',
        'research/chua_effective/', 'results/chua-effective/',
        'research/chua_knot_range/', 'results/chua-knot-range/',
        'research/chua_peak_knots/', 'results/chua-peak-knots/',
        'research/chua_quartet/', 'results/chua-quartet/',
        'research/chua_self/', 'results/chua-self/',
        'research/chua_symmetric/', 'results/chua-symmetric/',
        'research/chua_partner/', 'results/chua-partner/',
        'research/chua_join/', 'results/chua-join/',
        'research/chua_extended_knots/', 'results/chua-extended-knots/',
        'research/chua_finite_width/', 'results/chua-finite-width/',
        'research/chua_stopping/', 'results/chua-stopping/',
        'research/chua_rotation/', 'results/chua-rotation/',
        'research/chua_contact/', 'results/chua-contact/',
        'research/chua_grazing_example/', 'results/chua-grazing-example/',
        'research/chua_alternation/', 'results/chua-alternation/',
        'research/chua_separation/', 'results/chua-separation/',
        'research/chua_infinite_components/', 'results/chua-infinite-components/',
        'research/chua_peak_search/', 'results/chua-layer-forecast/',
        'results/chua-word-prediction/', 'results/chua-peak-search/',
    ]
    listed = subprocess.check_output(['git', 'ls-files', '-z', '--', *sources], cwd=ROOT)
    paths.update(ROOT / name for name in listed.decode('utf-8').split('\0') if name)
    data=dict(created_utc=datetime.now(timezone.utc).isoformat(),base_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
        sha256={p.relative_to(ROOT).as_posix():digest(p) for p in sorted(paths)},
        text_hash_normalization='CRLF is converted to LF for .py, .cl, .txt, .md, .json, .html, .csv, .js, .cjs, .svg, .lean, .toml, .yml, .ps1, .log, .cff and lean-toolchain; binary files are unchanged.',
        scope='File integrity for the periodic-orbit atlas, voltage-start experiments, interval certificates and partial formal proofs. The reports specify the mathematical assumptions and numerical checks.')
    manifest.write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8',newline='\n')
    print('Hashed',len(paths),'files')


if __name__=='__main__':main()
