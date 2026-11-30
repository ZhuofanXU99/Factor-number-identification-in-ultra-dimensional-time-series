function cleanup=acquire_lock(folder)
% Java NIO lock is automatically released on process exit or interruption.
file=java.io.RandomAccessFile(fullfile(folder,'run.lock'),'rw');channel=file.getChannel();lock=channel.tryLock();
assert(~isempty(lock),'seasonal:ConcurrentRun','Another process owns this season; wait for its checkpoint');cleanup=onCleanup(@()release(lock,channel,file));
end
function release(lock,channel,file)
lock.release();channel.close();file.close();
end
