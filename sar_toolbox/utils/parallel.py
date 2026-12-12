"""
Run download tasks in parallel worker processes under a progress bar, as the *-access commands do: each task's
printed output is shown above the bar when it finishes, so parallel tasks' messages don't interleave.

Processes rather than threads: partial downloads are named per process (<file>.<pid>.part), so two tasks fetching
the same file never collide, and each task opens its own HTTP connections.
"""

import io
from collections.abc import Callable, Hashable
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import redirect_stdout

# tqdm.auto: a widget bar in Jupyter (if ipywidgets is installed), a text bar in a terminal
from tqdm.auto import tqdm


def _run_captured(fn: Callable, args: tuple, errors: tuple[type[Exception], ...]):
    """Runs in a worker: fn(*args) with its printed output captured. Returns (result, error, output)."""
    output = io.StringIO()
    with redirect_stdout(output):
        try:
            return fn(*args), None, output.getvalue()
        except errors as exc:
            return None, str(exc), output.getvalue()


def run_parallel(
    fn: Callable,
    tasks: dict[Hashable, tuple[str, tuple]],
    workers: int,
    errors: tuple[type[Exception], ...],
    unit: str = "scene",
) -> tuple[dict, list[tuple[str, str]]]:
    """
    fn(*args) for each tasks[key] = (label, args), in up to `workers` processes, with a progress bar of tasks
    done. fn must be a module-level function (it's sent to the worker processes). A task raising one of errors
    fails on its own without stopping the others; any other exception stops the run.

    Returns ({key: fn's result, or None if it failed}, in tasks' order, and [(label, error)] for the failures).
    """
    if workers < 1:
        raise ValueError(f"workers must be at least 1, not {workers}")
    results: dict = dict.fromkeys(tasks)
    failures: list[tuple[str, str]] = []
    if not tasks:
        return results, failures

    with (
        ProcessPoolExecutor(max_workers=min(workers, len(tasks))) as pool,
        tqdm(
            total=len(tasks), desc=f"Downloading ({workers} workers)", unit=unit
        ) as bar,
    ):
        futures = {
            pool.submit(_run_captured, fn, args, errors): key
            for key, (_, args) in tasks.items()
        }
        for future in as_completed(futures):
            key = futures[future]
            label = tasks[key][0]
            result, error, output = future.result()
            bar.write(f"\n[{bar.n + 1}/{len(tasks)}] {label}")
            if output:
                bar.write(output.rstrip("\n"))
            if error:
                bar.write(f"  FAILED: {error}")
                failures.append((label, error))
            else:
                results[key] = result
            bar.update()
    return results, failures
