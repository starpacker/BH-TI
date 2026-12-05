import tempfile,unittest
from pathlib import Path
from p4_reproduction import redirect_outputs,prepare_output

class ProductionReproductionTests(unittest.TestCase):
    def test_analysis_tables_are_generated_without_overwriting_inputs(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);source=root/'checked/table.json';source.parent.mkdir();source.write_text('raw approved table')
            generated=root/'replay/table.json'
            with redirect_outputs({source:generated}):
                self.assertEqual(source.read_text(),'raw approved table')
                source.write_text('recomputed table')
                self.assertEqual(source.read_text(),'raw approved table')
                self.assertEqual(generated.read_text(),'recomputed table')
                with self.assertRaises(FileExistsError):source.write_text('overwritten')
                with self.assertRaisesRegex(ValueError,'undeclared'):(root/'other').write_text('unrequested')
            self.assertEqual(source.read_text(),'raw approved table')
            self.assertFalse((root/'other').exists())

    def test_replay_requires_a_new_external_directory(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)/'checkout';root.mkdir()
            with self.assertRaises(ValueError):prepare_output(root/'nested',root)
            with self.assertRaises(FileExistsError):prepare_output(root,root)
            out=Path(directory)/'new';prepare_output(out,root);self.assertTrue(out.is_dir())
            with self.assertRaises(FileExistsError):prepare_output(out,root)

if __name__=='__main__':unittest.main()
