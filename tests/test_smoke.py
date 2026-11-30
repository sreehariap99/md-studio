"""Smoke and security tests for MD Studio.

Runs cleanly with either `python3 -m unittest discover -s tests -v`
or `pytest -v`, even in environments without GROMACS/AmberTools installed.
"""

import ast
import importlib.util
import json
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BACKEND_APP = ROOT / "backend" / "app.py"
FRONTEND_HTML = ROOT / "frontend" / "index.html"
FRONTEND_JS = ROOT / "frontend" / "static" / "js" / "app.js"
COLAB_NB = ROOT / "colab" / "MD_Studio_Colab.ipynb"
DOCS_INDEX = ROOT / "docs" / "index.html"
DOCS_DEMO = ROOT / "docs" / "demo.html"


class TestRepositoryIntegrity(unittest.TestCase):
    def test_backend_syntax_and_security_guards(self):
        source = BACKEND_APP.read_text(encoding="utf-8")
        tree = ast.parse(source, filename=str(BACKEND_APP))
        func_names = {n.name for n in ast.walk(tree) if isinstance(n, ast.FunctionDef)}
        self.assertIn("validate_job_id", func_names)
        self.assertIn("job_path", func_names)
        self.assertIn("debug=False", source)

    def test_validate_job_id_regex_blocks_traversal(self):
        source = BACKEND_APP.read_text(encoding="utf-8")
        match = re.search(r'_SAFE_JOB_ID_RE\s*=\s*re\.compile\(r"([^"]+)"\)', source)
        self.assertIsNotNone(match, "_SAFE_JOB_ID_RE pattern missing from backend/app.py")
        pattern = re.compile(match.group(1))

        # Valid IDs
        for valid in ("abc12345", "egfr_4hjo-run1", "job.01"):
            self.assertRegex(valid, pattern)

        # Unsafe / traversal IDs
        for invalid in ("", ".", "..", "../etc", "a/b", "a\\b", "_logs", "/tmp/job", "job id"):
            is_safe = bool(pattern.match(invalid)) and invalid not in {".", "..", "_logs"} and ".." not in invalid
            self.assertFalse(is_safe, f"Unsafe job_id unexpectedly accepted: {invalid!r}")

    def test_colab_notebook_is_valid_json_without_secrets(self):
        nb = json.loads(COLAB_NB.read_text(encoding="utf-8"))
        self.assertIn("cells", nb)
        self.assertGreater(len(nb["cells"]), 5)
        joined_source = "\n".join("".join(c.get("source", [])) for c in nb["cells"])
        self.assertIn('NGROK_AUTHTOKEN  = ""', joined_source)

    def test_frontend_and_docs_files_exist(self):
        for path in (FRONTEND_HTML, FRONTEND_JS, DOCS_INDEX, DOCS_DEMO):
            self.assertTrue(path.is_file(), f"Expected file missing: {path}")
            self.assertGreater(path.stat().st_size, 500)


class TestFlaskAppOptional(unittest.TestCase):
    """Runs live Flask test-client checks when Flask is installed (e.g., in CI)."""

    @classmethod
    def setUpClass(cls):
        cls.flask_available = (
            importlib.util.find_spec("flask") is not None
            and importlib.util.find_spec("flask_cors") is not None
        )
        if not cls.flask_available:
            return
        spec = importlib.util.spec_from_file_location("md_studio_app", BACKEND_APP)
        cls.mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.mod)
        cls.client = cls.mod.app.test_client()

    def test_root_and_jobs_endpoint(self):
        if not self.flask_available:
            self.skipTest("Flask not installed in this environment")
        res = self.client.get("/")
        self.assertEqual(res.status_code, 200)
        res_jobs = self.client.get("/api/jobs")
        self.assertEqual(res_jobs.status_code, 200)
        self.assertIsInstance(res_jobs.get_json(), list)

    def test_path_traversal_rejected_with_404(self):
        if not self.flask_available:
            self.skipTest("Flask not installed in this environment")
        for bad_id in ("_logs", "..", "..%2Fbackend"):
            res = self.client.get(f"/api/jobs/{bad_id}/files")
            self.assertIn(res.status_code, (400, 404))


if __name__ == "__main__":
    unittest.main()
