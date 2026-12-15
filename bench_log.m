function bench_log(name, D)
%BENCH_LOG  Save one experiment (struct D) with a time stamp -> bench_<name>_<yyyymmdd_HHMMSS>.mat
fn = sprintf('bench_%s_%s.mat', name, datestr(now,'yyyymmdd_HHMMSS'));
save(fn, '-struct', 'D');  fprintf('saved %s\n', fn);
end
