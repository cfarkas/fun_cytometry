"""Metadata extraction and rejection of invented/stale file assignments."""
from pathlib import Path
from zipfile import ZipFile
import copy,json,sys,tempfile,unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import cytometry
import cytometry_metadata as m

class Metadata(unittest.TestCase):
    def fixture(self):
        inventory=[dict(file='sample.fcs',channels=[dict(channel='FITC-A')]),dict(file='negative.fcs',channels=[dict(channel='FITC-A')])]
        data=dict(schema_version=1,experiment=dict(title='Arbitrary reporter experiment',replicate_type='unconfirmed'),panel=[dict(marker='Reporter_X',channel='FITC-A',role='reporter',evidence='Explicit user mapping')],conditions=[dict(code='doseA',label='Dose A')],files=[dict(file='sample.fcs',sample='sample1',condition='doseA',role='sample',replicate=None,staining='stained',evidence='Document tube assignment'),dict(file='negative.fcs',sample='negative1',condition=None,role='control',replicate=None,staining='unstained',evidence='Document negative control')],control_map={'unstained':'negative.fcs'},control_relationships=[],objectives=[],unresolved=[dict(field='replicates',reason='not supplied')],analysis=dict(ready=False,mode='baseline',condition_order=['doseA']))
        return inventory,data
    def test_docx_and_plain_text_preserve_unicode_and_table_paragraphs(self):
        with tempfile.TemporaryDirectory() as directory:
            doc=Path(directory)/'description with spaces.docx'
            with ZipFile(doc,'w') as z:z.writestr('word/document.xml','<w:document xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main"><w:body><w:p><w:r><w:t>Δ15</w:t></w:r></w:p><w:tbl><w:tr><w:tc><w:p><w:r><w:t>IFNγ 30 ng/mL</w:t></w:r></w:p></w:tc></w:tr></w:tbl></w:body></w:document>')
            self.assertEqual(m.extract(doc),'Δ15\nIFNγ 30 ng/mL')
            txt=Path(directory)/'metadata.txt';txt.write_text('Any marker, any treatment.\nUnknown duration.')
            self.assertEqual(m.extract(txt),txt.read_text())
    def test_unknown_design_is_preserved_without_fake_replicates(self):
        inv,data=self.fixture();m.validate(data,inv)
        self.assertIsNone(data['files'][0]['replicate']);self.assertFalse(data['analysis']['ready'])
    def test_invented_duplicate_or_missing_file_is_rejected(self):
        inv,data=self.fixture()
        for files in [data['files'][:1],data['files']+[data['files'][0]],data['files']+[dict(data['files'][0],file='invented.fcs')]]:
            with self.subTest(files=len(files)),self.assertRaises(ValueError):m.validate({**data,'files':files},inv)
    def test_missing_detector_or_stale_inputs_are_rejected(self):
        inv,data=self.fixture();bad=copy.deepcopy(data);bad['panel'][0]['channel']='invented-A'
        with self.assertRaisesRegex(ValueError,'Detector'):m.validate(bad,inv)
        data['source_binding']={'fcs':'old'}
        with self.assertRaisesRegex(ValueError,'changed'):m.validate(data,inv,{'fcs':'new'})
    def test_unknown_replication_cannot_enable_inferential_analysis(self):
        inv,data=self.fixture();data['analysis'].update(ready=True,mode='experiment');data['unresolved']=[]
        with self.assertRaisesRegex(ValueError,'biological'):m.validate(data,inv)
    def test_provider_adapter_round_trip_and_cached_manifest(self):
        from unittest.mock import patch
        from types import SimpleNamespace
        inv,data=self.fixture()
        for row in inv:row['sha256']='dummy-'+row['file']
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);doc=root/'description.txt';doc.write_text('Arbitrary natural language experiment')
            output=root/'results';args=SimpleNamespace(input=root,output=output,metadata=[doc],manifest=None,metadata_llm_command='provider-adapter --json',metadata_only=True)
            response=SimpleNamespace(returncode=0,stdout=json.dumps(data))
            with patch.object(m,'inventory',return_value=inv),patch.object(m.subprocess,'run',return_value=response) as call:
                self.assertTrue(m.prepare(args));request=json.loads(call.call_args.kwargs['input']);self.assertEqual(request['metadata'][0]['text'],doc.read_text())
                call.assert_called_once();self.assertEqual(call.call_args.args[0],['provider-adapter','--json'])
            with patch.object(m,'inventory',return_value=inv),patch.object(m.subprocess,'run') as call:
                self.assertTrue(m.prepare(args));call.assert_not_called()
            self.assertTrue((output/'manifest.txt').exists());self.assertTrue((output/'methods.txt').exists())

if __name__=='__main__':unittest.main()
