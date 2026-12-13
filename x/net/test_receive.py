"""Offline. Never reads hub config or sends a request."""
import unittest
from unittest.mock import patch

import hub


class Inbox(unittest.TestCase):
    def test_truncated_page(self):
        first = {"msgs": [[i] for i in range(1, 201)], "last": 204}
        second = {"msgs": [[202], [204]], "last": 207}
        with patch.object(hub, "call", side_effect=[first, second]) as call:
            page = hub.receive()
            self.assertEqual(page["last"], 200)
            self.assertEqual(hub.receive(page["last"])["last"], 204)
            call.assert_called_with("GET", "/msg?after=200&wait=0")

    def test_empty_page_never_skips_a_concurrent_message(self):
        with patch.object(hub, "call", return_value={"msgs": [], "last": 11}):
            self.assertEqual(hub.receive(9)["last"], 9)


if __name__ == "__main__":
    unittest.main()
