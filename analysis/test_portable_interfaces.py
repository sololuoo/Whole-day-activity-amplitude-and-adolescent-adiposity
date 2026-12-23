"""Infrastructure checks: command preservation and approved aggregate publication."""
import importlib.util,json,shutil,subprocess,sys,tempfile,unittest
from pathlib import Path

HERE=Path(__file__).resolve().parent
class Interfaces(unittest.TestCase):
 def test_core_command_order_and_cycle_identity(self):
  spec=importlib.util.spec_from_file_location('core',HERE/'run_core_compute.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
  c=m.core_commands(HERE/'vendor/core','Rscript','python')
  self.assertEqual([s for _,s,_ in c[:5]],['00_environment_check.R','01_raw_data_audit.R','02_build_mec_frame.R','90_validate_stage01.R','03_finalize_stage01.R'])
  cycles=[r for r in c if r[1]=='07b_process_pax_cycle_onepass.py']
  self.assertEqual([r[2][-1] for r in cycles],['G','H']);self.assertNotEqual(cycles[0][0],cycles[1][0])
  self.assertEqual(c[-1][1],'70_report_secondary_outcomes.R')
  self.assertTrue(all((HERE/'vendor/core/scripts'/s).is_file() for _,s,_ in c))
 def test_overlay_whitelist_and_executable_payload(self):
  base=HERE.parent/'aggregate';allowed=json.loads((base/'frozen_manifest.json').read_text())
  with tempfile.TemporaryDirectory(prefix='ijbnpa-overlay-test-') as tmp:
   d=Path(tmp);run=d/'run';run.mkdir();bridge=d/'bridge';(bridge/'results').mkdir(parents=True)
   rel='daily_peak_share_bridge_20261104/results/increment_tests.csv'
   shutil.copyfile(base/rel,bridge/'results/increment_tests.csv')
   (bridge/'results/participant_secret.csv').write_text('SEQN,weight\n999999,1\n')
   names=['core','benchmark','body','shape','quantile','bridge'];plan={'roots':{k:str(d/k) for k in names},'reuse_branches':names}
   (run/'execution_plan.json').write_text(json.dumps(plan));(run/'stage_status.json').write_text(json.dumps({'scope':'synthetic interface test'}))
   out=d/'output';subprocess.run([sys.executable,str(HERE/'export_overlay.py'),'--run',str(run),'--base',str(base),'--bridge-root',str(bridge),'--out',str(out)],check=True,capture_output=True)
   payload={str(p.relative_to(out)).replace('\\','/') for p in out.rglob('*') if p.is_file() and p.name not in ['frozen_manifest.json','AGGREGATE_OVERLAY_MANIFEST.json']}
   self.assertEqual(payload,{r['file'] for r in allowed})
   self.assertTrue((out/'BH_harmonized_integration_20261105/harmonize.py').is_file())
   self.assertFalse((out/'daily_peak_share_bridge_20261104/results/participant_secret.csv').exists())
   report=json.loads((out/'AGGREGATE_OVERLAY_MANIFEST.json').read_text());self.assertEqual(report['files'],len(allowed))
   self.assertEqual(next(r for r in report['sources'] if r['path']==rel)['scope'],'NEW_RUN_AGGREGATE')

if __name__=='__main__':unittest.main(verbosity=2)
