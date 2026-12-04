"""Provider-neutral LLM adapter (any OpenAI-compatible /chat/completions API).

Disabled until LLM_API_KEY, LLM_BASE_URL and LLM_MODEL are all set.
"""
from __future__ import annotations

import os

import httpx


class LLMClient:
    def __init__(self) -> None:
        self.api_key = os.getenv("LLM_API_KEY", "").strip()
        self.base_url = os.getenv("LLM_BASE_URL", "").strip().rstrip("/")
        self.model = os.getenv("LLM_MODEL", "").strip()

    @property
    def enabled(self) -> bool:
        return bool(self.api_key and self.base_url and self.model)

    def complete(self, system: str, user: str) -> str:
        response = httpx.post(
            f"{self.base_url}/chat/completions",
            headers={"Authorization": f"Bearer {self.api_key}"},
            json={
                "model": self.model,
                "temperature": 0.1,
                "messages": [{"role": "system", "content": system}, {"role": "user", "content": user}],
            },
            timeout=90,
        )
        response.raise_for_status()
        return response.json()["choices"][0]["message"]["content"]
