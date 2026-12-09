from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import threading
import unittest
from unittest.mock import patch

import benchmark


class Handler(BaseHTTPRequestHandler):
    calls = {}

    def log_message(self, *args):
        pass

    def send(self, status, payload):
        body = json.dumps(payload).encode()
        self.send_response(status)
        self.send_header("Content-Type", "application/fhir+json")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        base = f"http://127.0.0.1:{self.server.server_port}"
        Handler.calls[self.path] = Handler.calls.get(self.path, 0) + 1
        if self.path.startswith("/Observation?page=2"):
            entries = [{"resource": {"resourceType": "Observation", "id": "c"}},
                       {"resource": {"resourceType": "Observation", "id": "b"}}]
            self.send(200, {"resourceType": "Bundle", "entry": entries, "link": []})
        elif self.path.startswith("/Observation"):
            entries = [{"resource": {"resourceType": "Observation", "id": "a"}},
                       {"resource": {"resourceType": "Observation", "id": "b"}},
                       {"resource": {"resourceType": "Patient", "id": "p"}, "search": {"mode": "include"}}]
            self.send(200, {"resourceType": "Bundle", "total": 1, "entry": entries,
                            "link": [{"relation": "next", "url": f"{base}/Observation?page=2"}]})
        elif self.path.startswith("/Flaky") and Handler.calls[self.path] == 1:
            self.send(503, {"error": {"message": "backend unavailable"}})
        elif self.path.startswith("/Flaky"):
            self.send(200, {"resourceType": "Bundle", "entry": []})
        elif self.path.startswith("/Forbidden"):
            self.send(403, {"error": {"message": "Permission denied"}})
        else:
            self.send(400, {"resourceType": "OperationOutcome",
                            "issue": [{"severity": "error", "diagnostics": "unknown search parameter"}]})


class BenchmarkTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        threading.Thread(target=cls.server.serve_forever, daemon=True).start()
        cls.base = f"http://127.0.0.1:{cls.server.server_port}"

    @classmethod
    def tearDownClass(cls):
        cls.server.shutdown()
        cls.server.server_close()

    def test_counts_unique_matches_across_pages_not_bundle_total(self):
        result = benchmark.search(self.base, "Observation", {"_count": 2})
        self.assertEqual(result["matches"], 3)
        self.assertEqual(result["pages"], 2)
        self.assertEqual(result["bundle_total_reported"], 1)

    def test_retries_server_errors(self):
        with patch("benchmark.time.sleep"):
            payload, _ = benchmark.request("GET", f"{self.base}/Flaky")
        self.assertEqual(payload["resourceType"], "Bundle")

    def test_permission_error_explains_cause(self):
        with self.assertRaisesRegex(benchmark.BenchmarkError, "HTTP 403.*lacks permission.*Permission denied"):
            benchmark.request("GET", f"{self.base}/Forbidden")

    def test_invalid_request_shows_server_diagnostics(self):
        with self.assertRaisesRegex(benchmark.BenchmarkError, "HTTP 400.*unknown search parameter"):
            benchmark.request("GET", f"{self.base}/Other")


if __name__ == "__main__":
    unittest.main()
