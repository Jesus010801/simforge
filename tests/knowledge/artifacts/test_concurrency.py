"""Real POSIX processes with deterministic lock-contention proofs."""
import multiprocessing as mp
import pytest
from sski_artifact_contract import ref, eid
from simforge.knowledge.storage.filesystem_artifact_registry import FilesystemArtifactRegistry as FS
from simforge.knowledge.storage.artifact_registry import ArtifactBindingConflictError, ArtifactNotFoundError


def _result_writer(root, reference, payload, results, hold_ready=None, release=None,
                   prove_contention=False, bypass_lock=False):
    registry = FS(root)
    if hold_ready is not None:
        publish = registry._publish
        def paused(dirs, temporary, namespace, name):
            if namespace == 'bindings':
                hold_ready.set()
                assert release.wait(15)
            publish(dirs, temporary, namespace, name)
        registry._publish = paused
    if prove_contention or bypass_lock:
        import simforge.knowledge.storage.filesystem_artifact_registry as module
        actual_flock = module._fcntl.flock
        def probed_flock(fd, operation):
            if operation & module._fcntl.LOCK_EX:
                if bypass_lock:
                    results.put(('lock_probe', False))
                    return None
                try:
                    actual_flock(fd, operation | module._fcntl.LOCK_NB)
                except BlockingIOError:
                    results.put(('lock_probe', True))
                else:
                    actual_flock(fd, module._fcntl.LOCK_UN)
                    results.put(('lock_probe', False))
            return actual_flock(fd, operation)
        module._fcntl.flock = probed_flock
    try:
        result = registry.register(reference, payload)
        results.put(('ok', result.to_canonical_bytes()))
    except ArtifactBindingConflictError:
        results.put(('conflict', None))
    except BaseException as error:
        results.put(('error', type(error).__name__, str(error)))


def _join(workers):
    for worker in workers:
        worker.join(15)
        if worker.is_alive():
            worker.terminate()
            worker.join()
            pytest.fail('child process timed out')
        assert worker.exitcode == 0


def _controlled_race(tmp_path, mode, *, bypass_lock=False):
    ctx = mp.get_context('fork')
    ready, release, results = ctx.Event(), ctx.Event(), ctx.Queue()
    if mode == 'shared':
        first = (ref(b'payload', n=1), b'payload')
        second = (ref(b'payload', n=2), b'payload')
    else:
        first = (ref(b'payload'), b'payload')
        second_payload = b'other' if mode == 'conflict' else b'payload'
        second = (ref(second_payload), second_payload)
    first_worker = ctx.Process(target=_result_writer,
        args=(tmp_path, *first, results, ready, release))
    first_worker.start()
    assert ready.wait(15), 'first process did not reach binding publication under flock'
    second_worker = ctx.Process(target=_result_writer,
        args=(tmp_path, *second, results), kwargs={
            'prove_contention': not bypass_lock, 'bypass_lock': bypass_lock})
    second_worker.start()
    probe = results.get(timeout=15)
    assert probe[0] == 'lock_probe'
    release.set()
    _join([first_worker, second_worker])
    observed = [results.get(timeout=5) for _ in range(2)]
    return probe[1], observed


@pytest.mark.parametrize('mode', ['identical', 'conflict', 'shared'])
def test_multiprocess_registration_contends_inside_registry_lock(tmp_path, mode):
    contended, observed = _controlled_race(tmp_path, mode)
    assert contended is True
    outcomes = [item[0] for item in observed]
    assert outcomes.count('ok') == (1 if mode == 'conflict' else 2)
    assert outcomes.count('conflict') == (1 if mode == 'conflict' else 0)
    assert 'error' not in outcomes
    registry = FS(tmp_path)
    assert registry.verify(eid()) == registry.get_ref(eid())
    if mode == 'identical':
        assert observed[0][1] == observed[1][1]
    if mode == 'conflict':
        assert registry.read(eid()) in (b'payload', b'other')
    if mode == 'shared':
        assert registry.read(eid(2)) == registry.read(eid()) == b'payload'


def test_contention_oracle_detects_bypassed_cross_process_lock(tmp_path):
    contended, observed = _controlled_race(tmp_path, 'conflict', bypass_lock=True)
    # With the second process bypassing flock it commits while the first is
    # paused; resuming the first then collides at immutable binding publication.
    with pytest.raises(AssertionError):
        assert contended is True
    assert contended is False
    assert sum(item[0] == 'ok' for item in observed) == 1
    assert sum(item[0] == 'error' for item in observed) == 1


def _paused_writer(root, ready, release, committed, finish):
    registry = FS(root)
    publish = registry._publish
    def paused(dirs, temporary, namespace, name):
        if namespace == 'bindings':
            ready.set()
            assert release.wait(15)
        publish(dirs, temporary, namespace, name)
        if namespace == 'bindings':
            committed.set()
            assert finish.wait(15)
    registry._publish = paused
    registry.register(ref(), b'payload')


def test_reader_visibility_at_commit(tmp_path):
    ctx = mp.get_context('fork')
    ready, release, committed, finish = [ctx.Event() for _ in range(4)]
    worker = ctx.Process(target=_paused_writer, args=(tmp_path, ready, release, committed, finish))
    worker.start()
    try:
        assert ready.wait(15)
        reader = FS(tmp_path)
        for method in ('get_ref', 'read', 'verify'):
            with pytest.raises(ArtifactNotFoundError):
                getattr(reader, method)(eid())
        release.set()
        assert committed.wait(15)
        assert reader.get_ref(eid()) == ref()
        assert reader.read(eid()) == b'payload'
        assert reader.verify(eid()) == ref()
    finally:
        release.set()
        finish.set()
        _join([worker])


def test_independent_handles(tmp_path):
    first, second = FS(tmp_path), FS(tmp_path)
    first.register(ref(), b'payload')
    assert second.register(ref(), b'payload') == ref()
    assert second.read(eid()) == b'payload'


@pytest.mark.parametrize('after_commit', [False, True])
def test_process_interruption_and_restart(tmp_path, after_commit):
    ctx = mp.get_context('fork')
    ready, release, committed, finish = [ctx.Event() for _ in range(4)]
    worker = ctx.Process(target=_paused_writer, args=(tmp_path, ready, release, committed, finish))
    worker.start()
    try:
        assert ready.wait(15)
        if after_commit:
            release.set()
            assert committed.wait(15)
    finally:
        worker.terminate()
        worker.join(15)
    assert not worker.is_alive()
    registry = FS(tmp_path)
    if after_commit:
        assert registry.verify(eid()) == ref()
    else:
        with pytest.raises(ArtifactNotFoundError):
            registry.get_ref(eid())
    assert registry.register(ref(), b'payload') == ref()
    assert registry.read(eid()) == b'payload'
