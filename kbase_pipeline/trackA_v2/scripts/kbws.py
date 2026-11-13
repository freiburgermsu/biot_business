"""Minimal read-only KBase Workspace client (token read from ~/.kbase/token, never printed).
Only read methods are allowed."""
import json
import os
import urllib.request

WS = "https://kbase.us/services/ws"
READ_ONLY = {"get_objects2", "list_objects", "get_object_info3", "get_workspace_info", "get_object_provenance",
             "get_object_history", "ver"}


def ws_call(method, params, auth=True):
    if method not in READ_ONLY:
        raise RuntimeError(f"refusing non-read method {method}")
    headers = {}
    if auth:
        headers["Authorization"] = open(os.path.expanduser("~/.kbase/token")).read().strip()
    req = urllib.request.Request(WS, data=json.dumps({"method": f"Workspace.{method}", "version": "1.1", "id": "1",
                                                      "params": [params]}).encode(), headers=headers)
    r = json.load(urllib.request.urlopen(req, timeout=3600))
    if "error" in r:
        raise RuntimeError(r["error"]["message"][:500])
    return r["result"][0]
