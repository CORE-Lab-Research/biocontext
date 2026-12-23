# Contributing to BioContext

Thank you for your interest in contributing to BioContext! We welcome contributions from researchers, bioinformaticians, and software engineers.

Please read our [Code of Conduct](CODE_OF_CONDUCT.md) and [Security Policy](SECURITY.md) before participating in our community.

---

## Getting Started

### Prerequisites
- Python 3.11 or higher
- [uv](https://docs.astral.sh/uv/) (recommended package installer and resolver) or `pip`
- Git

### Development Setup

1. Fork the repository on GitHub and clone your fork:
   ```bash
   git clone https://github.com/<your-username>/biocontext.git
   cd biocontext
   ```

2. Add the upstream repository remote:
   ```bash
   git remote add upstream https://github.com/CORE-Lab-Research/biocontext.git
   ```

3. Create a virtual environment and install dependencies with development tools:
   ```bash
   uv sync
   ```

---

## Architecture & Code Organization

```
src/biocontext/
├── base.py       # BaseBioAdapter abstract class, SQLiteCache, AsyncRateLimiter
├── config.py     # ClientConfig, RateLimitConfig, CLI_COMMANDS_REGISTRY
├── provenance.py # SourceProvenance: source, fetch time, release and licence of data
├── schemas.py    # Pydantic v2 domain models (GeneEntity, ProteinEntity, GOAnnotation, PathwayContext)
├── adapters/     # Database adapters, one module per source
├── resolver.py   # EntityResolver multi-authority resolution engine & batch engine
├── server.py     # FastMCP tool-calling interface for AI agents
├── cli.py        # CLI subcommand parsers and argument handlers
└── logging.py    # Structured logging formatted to stderr
```

---

## How to Build a New Biological Adapter

BioContext follows an extensible adapter pattern. To connect a new biological database:

### Step 1: Subclass `BaseBioAdapter`
Add a module for the source in `src/biocontext/adapters/` and export the class in its `__init__.py`. All adapters must inherit from `BaseBioAdapter` in [`base.py`](src/biocontext/base.py):

```python
from typing import Any, Dict, Optional
from biocontext.adapters._url import quote_path
from biocontext.base import AsyncRateLimiter, BaseBioAdapter, SQLiteCache
from biocontext.config import ClientConfig
from biocontext.schemas import MyEntity

class MyNewBioAdapter(BaseBioAdapter):
    """Adapter for MyNewDatabase REST API."""
    CACHE_NAMESPACE = "mynewdb"
    LICENCE = "CC-BY-4.0"  # URL of the page that states it
    BASE_URL = "https://api.mynewdatabase.org"

    def __init__(self, cache: Optional[SQLiteCache] = None, email: Optional[str] = None):
        super().__init__(name="MyNewDatabase", cache=cache)
        self.email = ClientConfig.get_email(email)
        self.headers = ClientConfig.get_headers(self.email)
        self.rate_limiter = AsyncRateLimiter(requests_per_second=5.0)

    def normalize(self, record: Dict[str, Any]) -> Optional[MyEntity]:
        """Validate a raw record and convert it to a model."""
        if not record.get("id"):
            return None
        return MyEntity(id=record["id"], name=record.get("name") or record["id"])

    async def fetch_by_id(self, record_id: str) -> Optional[MyEntity]:
        cache_key = f"record:{record_id.upper()}"
        cached = self._cache_get(cache_key)
        if cached:
            return MyEntity(**cached)

        # fetch retries, returns None for "not found", and raises UpstreamError
        # when the source does not answer
        response = await self.fetch(f"{self.BASE_URL}/records/{quote_path(record_id)}")
        entity = self.normalize(response.data) if response and response.data else None
        if not entity:
            return None

        # Attach the provenance before caching, so that retrieved_at stays the fetch time
        self.attach_provenance(entity, response, entity.id)
        self._cache_set(cache_key, entity.model_dump())
        return entity
```

If the source states its release, override `_stated_version` (in the response itself) or set `VERSION_URL` and override `_parse_version` (separate endpoint). Otherwise `source_version` stays `None`; never guess it.

### Step 2: Define Strongly-Typed Schemas
Add domain models in [`schemas.py`](src/biocontext/schemas.py) using Pydantic v2:
```python
class MyEntity(BaseModel):
    id: str
    name: str
    provenance: List[SourceProvenance] = Field(default_factory=list)
```

### Step 3: Wire into `EntityResolver` and `server.py`
1. Instantiate the adapter in `EntityResolver.__init__()` ([`resolver.py`](src/biocontext/resolver.py)).
2. Expose an MCP tool in `server.py` decorated with `@mcp.tool()` for AI clients.
3. Register the CLI subcommand in `config.py` and `cli.py`.

---

## Testing & Quality Assurance

All contributions must pass existing tests and include tests for new functionality.

1. **Run the offline test suite first** (deterministic, finishes in seconds):
   ```bash
   uv run pytest tests/ -m "not network"
   ```
   Every test outside the offline modules (e.g. `tests/test_resolver_integrity.py`) calls live upstream APIs and is
   marked `network` automatically by `tests/conftest.py`. Add new offline modules to
   `OFFLINE_MODULES` there.

   Adapters are tested offline against recorded responses in `tests/recordings/`. For a new adapter, or
   when an adapter sends a different request, add its calls to `CALLS` in `tests/recorded_upstream.py`,
   record them, and check the shortened result before committing it:
   ```bash
   uv run python tests/recorded_upstream.py HGNC
   ```

   **Then run the full test suite** (live APIs, takes several minutes; each test is capped
   at 120 s by `pytest-timeout`):
   ```bash
   uv run pytest tests/ -v
   ```

2. **Run specific test suites**:
   ```bash
   # Core resolver & schemas
   uv run pytest tests/test_resolver.py -v

   # Biological benchmark accuracy (50 curated test cases)
   uv run pytest tests/test_benchmark.py -v

   # High-throughput batch processing engine
   uv run pytest tests/test_batch_processing.py -v

   # Functional annotations & Pathways
   uv run pytest tests/test_go_adapter.py tests/test_reactome_adapter.py -v

   # MCP Server tool execution
   uv run pytest tests/test_server.py -v
   ```

3. **Verify CLI subcommands**:
   ```bash
   uv run biocontext --help
   uv run biocontext resolve TP53
   uv run biocontext batch TP53 EGFR BRCA1
   uv run biocontext annotate TP53
   uv run biocontext pathway TP53
   ```

---

## Commit Guidelines

We follow the [Conventional Commits](https://www.conventionalcommits.org/) convention:

- `feat(scope): add new feature or adapter`
- `fix(scope): fix bug or error handling`
- `docs: update documentation or README`
- `test: add or update test suites`
- `refactor: code changes without altering external behavior`

**Git Hygiene Notice**: Do not add AI attribution trailers (e.g. `Co-Authored-By: <AI>`) in commit messages.

---

## Pull Request Process

1. Ensure all tests pass locally (`uv run pytest tests/`).
2. Push your topic branch to your fork:
   ```bash
   git push origin feat/your-feature-name
   ```
3. Open a Pull Request against the `main` branch of `CORE-Lab-Research/biocontext`.
4. Fill out the PR template describing the purpose of the change, test results, and any relevant issue references.
5. Maintainers will review your PR and coordinate merging.
