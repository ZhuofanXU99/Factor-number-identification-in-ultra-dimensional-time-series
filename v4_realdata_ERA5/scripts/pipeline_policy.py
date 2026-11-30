"""Bounded, persistent retries for stage processes (not failed model candidates)."""
MAX_ATTEMPTS = 3
BACKOFF_SECONDS = 300


def can_attempt(stage, kind, epoch):
    attempts = stage.get(f'{kind}_attempts', 0)
    if attempts >= MAX_ATTEMPTS:
        return False
    return attempts == 0 or epoch >= stage.get(f'{kind}_next_retry_epoch', 0)


def begin(stage, kind):
    stage[f'{kind}_attempts'] = stage.get(f'{kind}_attempts', 0) + 1
    stage['status'] = 'MODELING' if kind == 'model' else 'FINALIZING_CALIBRATION'


def finish(stage, kind, exit_code, output_complete, epoch):
    success = exit_code == 0 and output_complete
    stage[f'{kind}_exit_code'] = exit_code
    if success:
        stage.pop(f'{kind}_next_retry_epoch', None)
        stage['status'] = 'COMPLETE' if kind == 'model' else 'CALIBRATION_READY'
    else:
        stage[f'{kind}_next_retry_epoch'] = epoch + BACKOFF_SECONDS * stage[f'{kind}_attempts']
        stage['status'] = ('FAILED_' if stage[f'{kind}_attempts'] >= MAX_ATTEMPTS else 'RETRY_') + kind.upper()
    return success
