            throw std::runtime_error(
                "output directory uses threshold " + std::to_string(previous_threshold) +
                "; requested --threshold " + std::to_string(threshold) +
                ". Use a fresh output directory when changing --threshold.");
        }
    }
    for (SliceDirection dir : directions_to_run) {
        const std::string dname = direction_name(dir);
        fs::create_directories(output_fs_path / dname);
        fs::create_directories(output_fs_path / (dname + "_img"));
    }

    if (part_id == 0) {
        Json metadata;
        metadata["spiral-step"] = spiral_step;
        metadata["grid-step"] = grid_step;
        metadata["sparse-volume"] = sparse_volume;
        metadata["input-level"] = input_level;
        metadata["chunk-budget-mib"] = chunk_budget_mib;
        metadata["io-threads"] = io_threads;
        if (threshold != 1) {
            metadata["threshold"] = threshold;
        }
        metadata["preview-every"] = preview_every;
        metadata["verify-grid-save"] = verify_grid_save;
        metadata["debug-per-slice"] = debug_per_slice;
        metadata["prune-min-length-px"] = prune_params.minLengthPx;
        // Other shards may be validating this file while shard 0 updates it.
        vcr::zarr::atomicWrite(metadata_path, metadata.dump(4) + "\n", vcr::zarr::Durability::Fsync);
    }

    int num_threads = omp_get_max_threads();
    if (num_threads == 0) num_threads = 1;

    struct DirectionShardPlan {
        SliceDirection dir;
        std::vector<vc::core::util::NormalGridSampledChunkPlan> chunkPlans;
        size_t shardSliceTotal = 0;
        size_t shardSampledTotal = 0;
    };
    std::vector<DirectionShardPlan> direction_plans;
    direction_plans.reserve(directions_to_run.size());
    for (SliceDirection dir : directions_to_run) {
        auto plans = vc::core::util::planNormalGridSampledChunks(
            shape,
            source_chunk_shape,
            to_normal_grid_direction(dir),
            sparse_volume);
        const size_t total_chunks = plans.size();
        const size_t lo = (total_chunks * static_cast<size_t>(part_id)) / static_cast<size_t>(num_parts);
        const size_t hi = (total_chunks * static_cast<size_t>(part_id + 1)) / static_cast<size_t>(num_parts);

        DirectionShardPlan dp;
        dp.dir = dir;
        dp.chunkPlans.assign(
            std::make_move_iterator(plans.begin() + lo),
            std::make_move_iterator(plans.begin() + hi));
        for (const auto& cp : dp.chunkPlans) {
            dp.shardSliceTotal += cp.sourceSliceCount;
            dp.shardSampledTotal += cp.sampledSlices.size();
        }
        std::cout << "Shard plan " << direction_name(dir) << ": "
                  << dp.chunkPlans.size() << "/" << total_chunks << " source chunks, "
                  << dp.shardSampledTotal << " sampled slices, "
                  << dp.shardSliceTotal << " source slices." << std::endl;
        direction_plans.push_back(std::move(dp));
    }

    RunMetrics run_metrics;
    run_metrics.inputPath = input_path;
    run_metrics.outputPath = output_path;
    run_metrics.inputLevel = input_level;
    run_metrics.sparseVolume = sparse_volume;
    run_metrics.gridStep = grid_step;
    run_metrics.spiralStep = spiral_step;
    run_metrics.chunkBudgetMiB = chunk_budget_mib;
    run_metrics.previewEvery = preview_every;
    run_metrics.verifyGridSave = verify_grid_save;
    run_metrics.ompThreads = num_threads;
    run_metrics.ioThreads = io_threads;
    run_metrics.numParts = num_parts;
    run_metrics.partId = part_id;
    run_metrics.levelShape = shape;
    run_metrics.totalSlicesAllDirs = 0;
    run_metrics.totalUnsampledAllDirs = 0;
    for (const auto& dp : direction_plans) {
        run_metrics.totalSlicesAllDirs += dp.shardSliceTotal;
        run_metrics.totalUnsampledAllDirs += (dp.shardSliceTotal - dp.shardSampledTotal);
    }

    // Run-level rate state. We report the rate over the most recent reporting
    // interval (not cumulative since start), so the displayed rate and ETA
    // track the steady-state speed instead of being skewed by an early burst
    // (e.g. the first chunks finishing fast because they're empty).
    const auto run_start_time = std::chrono::steady_clock::now();
    auto last_sample_time = run_start_time;
    size_t last_sample_effort_done = 0;
    size_t last_sample_active_done = 0;

    for (const auto& dir_plan : direction_plans) {
        const SliceDirection dir = dir_plan.dir;
        DirectionMetrics dir_metrics;
        dir_metrics.direction = direction_name(dir);

        const size_t num_slices = dir_plan.shardSliceTotal;
        dir_metrics.numSlices = num_slices;

        const size_t chunk_budget_bytes = chunk_budget_mib * 1024ull * 1024ull;
        const auto& sampled_chunk_plans = dir_plan.chunkPlans;
        const size_t sampled_slices_total = dir_plan.shardSampledTotal;
        dir_metrics.sampledSlices = sampled_slices_total;
        dir_metrics.sourceChunksTouched = sampled_chunk_plans.size();

        size_t processed = num_slices - sampled_slices_total;
        size_t skipped_existing = 0;
        size_t unsampled = num_slices - sampled_slices_total;
        size_t total_size = 0;
        size_t total_segments = 0;
        size_t total_buckets = 0;

        auto last_report_time = std::chrono::steady_clock::now();
        auto start_time = std::chrono::steady_clock::now();
        std::atomic<size_t> written_counter{0};
        std::atomic<size_t> slice_done_counter{0};
        const size_t slice_progress_total = sampled_slices_total;
        run_metrics.totalProcessedAllDirs += unsampled;
        run_metrics.totalUnsampledAccountedAllDirs += unsampled;

        const cv::Size slice_size = vc::core::util::normalGridSliceSize(
            shape,
            to_normal_grid_direction(dir));
        const cv::Rect whole_slice(cv::Point(0, 0), slice_size);
        dir_metrics.bytesPerSlice = static_cast<size_t>(slice_size.width) * static_cast<size_t>(slice_size.height);
        const size_t chunk_count_z = (shape[0] + source_chunk_shape[0] - 1) / source_chunk_shape[0];
        const size_t chunk_count_y = (shape[1] + source_chunk_shape[1] - 1) / source_chunk_shape[1];
        const size_t chunk_count_x = (shape[2] + source_chunk_shape[2] - 1) / source_chunk_shape[2];

        const double bytes_per_slice_mib =
            static_cast<double>(dir_metrics.bytesPerSlice) / (1024.0 * 1024.0);
        std::cout << "Direction " << dir_metrics.direction << " starting: "
                  << sampled_chunk_plans.size() << " source chunks, "
                  << sampled_slices_total << " sampled slices to process."
                  << " bytes_per_slice=" << std::fixed << std::setprecision(1)
                  << bytes_per_slice_mib << "MiB"
                  << " budget=" << chunk_budget_mib << "MiB"
                  << std::endl;

        size_t chunk_index = 0;
        for (const auto& source_chunk_plan : sampled_chunk_plans) {
            ++chunk_index;
            std::cout << "  [" << dir_metrics.direction << "] source chunk "
                      << chunk_index << "/" << sampled_chunk_plans.size()
                      << " (sourceChunkIndex=" << source_chunk_plan.sourceChunkIndex
                      << ", " << source_chunk_plan.sampledSlices.size() << " sampled slices)"
                      << std::endl;
            const size_t layer_slices = source_chunk_plan.sampledSlices.size();
            std::vector<SliceTask> tasks;
            std::vector<int> local_slices;
            const auto prep_start = std::chrono::steady_clock::now();
            for (const auto& sampled : source_chunk_plan.sampledSlices) {
                SliceTask task;
                task.sliceIndex = sampled.sliceIndex;

                char filename[256];
                snprintf(filename, sizeof(filename), "%06zu.grid", sampled.sliceIndex);
                task.outPath = output_fs_path / dir_metrics.direction / filename;
                task.tmpPath = fs::path(task.outPath.string() + ".tmp");

                char preview_filename[256];
                snprintf(preview_filename, sizeof(preview_filename), "%06zu.jpg", sampled.sliceIndex);
                task.previewPath = output_fs_path / (dir_metrics.direction + "_img") / preview_filename;

                if (fs::exists(task.outPath)) {
                    if (debug_per_slice) {
                        const auto p = take_progress(
                            slice_done_counter, start_time, slice_progress_total);
                        log_slice_existing(dir_metrics.direction, task.sliceIndex, p);
                    }
                    continue;
                }
                tasks.push_back(std::move(task));
                local_slices.push_back(static_cast<int>(sampled.localSliceIndex));
            }
            const size_t layer_existing = layer_slices - tasks.size();
            processed += layer_existing;
            skipped_existing += layer_existing;
            run_metrics.totalProcessedAllDirs += layer_existing;
            run_metrics.totalSkippedAllDirs += layer_existing;
            if (debug_per_slice) {
                log_batch(dir_metrics.direction, chunk_index,
                          sampled_chunk_plans.size(), layer_slices, layer_existing,
                          tasks.size(), seconds_since(prep_start),
                          seconds_since(start_time));
            }

            // One pass per source chunk layer, or several when its surface does
            // not fit the budget.
            for (size_t pass_start = 0, pass_size = 0; pass_start < tasks.size(); pass_start += pass_size) {
                const auto read_start = std::chrono::steady_clock::now();
                const vc::core::util::BinaryChunkLayer layer(
                    input_array,
                    to_normal_grid_direction(dir),
                    source_chunk_plan.sourceChunkIndex,
                    std::span<const int>(local_slices).subspan(pass_start),
                    chunk_budget_bytes,
                    io_threads,
                    static_cast<uint8_t>(threshold));
                const double read_seconds = seconds_since(read_start);
                record_timing(dir_metrics, "read_chunk", read_seconds);
                pass_size = layer.sliceCount();
                dir_metrics.maxSlicesPerPass = std::max(dir_metrics.maxSlicesPerPass, pass_size);
                dir_metrics.maxHeldBytes = std::max(dir_metrics.maxHeldBytes, layer.bytes());
                if (debug_per_slice) {
                    log_chunk_io(dir_metrics.direction, chunk_index,
                                 sampled_chunk_plans.size(),
                                 source_chunk_plan.sourceChunkIndex,
                                 pass_size,
                                 read_seconds,
                                 seconds_since(start_time));
                }

                std::vector<cv::Rect> parts(pass_size);
                size_t max_part_bytes = 1;
                for (size_t i = 0; i < pass_size; ++i) {
                    parts[i] = layer.occupied(i);
                    max_part_bytes = std::max(
                        max_part_bytes,
                        static_cast<size_t>(parts[i].width) * static_cast<size_t>(parts[i].height));
                }

                std::vector<ThreadSliceStats> thread_stats(static_cast<size_t>(num_threads));

                // Each worker has a slice image and a distance map. Cap the team so
                // that each kind stays within the budget, and free them with the
                // pass: later passes may use fewer workers on larger slices.
                const int slice_team_threads = static_cast<int>(std::clamp<size_t>(
                    std::min(pass_size, chunk_budget_bytes / max_part_bytes),
                    1, static_cast<size_t>(num_threads)));

                std::vector<ThreadScratch> thread_scratch(static_cast<size_t>(slice_team_threads));
                std::vector<uint8_t> preview;  // one full slice, shared

                #pragma omp parallel for schedule(dynamic) num_threads(slice_team_threads)
                for (size_t i = 0; i < pass_size; ++i) {
                    const int tid = omp_get_thread_num();
                    ThreadSliceStats& local_stats = thread_stats[static_cast<size_t>(tid)];
                    ThreadScratch& scratch = thread_scratch[static_cast<size_t>(tid)];
                    const SliceTask& task = tasks[pass_start + i];
                    const cv::Rect& part = parts[i];

                    if (part.empty()) {
                        std::ofstream ofs(task.outPath);
                        ++local_stats.emptyBinary;
                        ++local_stats.processed;
                        if (debug_per_slice) {
                            const auto p = take_progress(
                                slice_done_counter, start_time, slice_progress_total);
                            log_slice_empty_binary(dir_metrics.direction,
                                task.sliceIndex, tid, p,
                                slice_size.width, slice_size.height);
                        }
                        continue;
                    }

                    scratch.traces.clear();
                    const auto thinning_start = std::chrono::steady_clock::now();
                    vcr::thinning::Stats thinning_stats;
                    // The image doubles as the visited map.
                    layer.draw(i, part, scratch.image);
                    vcr::thinning::trace(scratch.image.data(), part.height, part.width,
                        scratch.image.data(), &scratch.traces, scratch.thinning,
                        &thinning_stats, prune_params);
                    for (auto& trace : scratch.traces) {
                        for (auto& point : trace) {
                            point.x += part.x;
                            point.y += part.y;
                        }
                    }
                    const double thinning_seconds = seconds_since(thinning_start);
                    record_timing(local_stats, "thinning", thinning_seconds);
                    local_stats.thinningStats.accumulate(thinning_stats);
                    ++local_stats.thinningCalls;

                    if (scratch.traces.empty()) {
                        std::ofstream ofs(task.outPath);
                        ++local_stats.emptyTrace;
                        ++local_stats.processed;
                        if (debug_per_slice) {
                            const auto p = take_progress(
                                slice_done_counter, start_time, slice_progress_total);
                            log_slice_empty_trace(dir_metrics.direction,
                                task.sliceIndex, tid, p, thinning_seconds);
                        }
                        continue;
                    }

                    vc::core::util::GridStore grid_store(
                        whole_slice,
                        grid_step);

                    const auto populate_start = std::chrono::steady_clock::now();
                    vc::core::util::populate_normal_grid(scratch.traces, grid_store, spiral_step);
                    const double populate_seconds = seconds_since(populate_start);
                    record_timing(local_stats, "populate_grid", populate_seconds);

                    const auto save_start = std::chrono::steady_clock::now();
                    grid_store.save(task.tmpPath.string(), vc::core::util::GridStore::SaveOptions{
                        .verify_reload = verify_grid_save,
                    });
                    fs::rename(task.tmpPath, task.outPath);
                    const double save_seconds = seconds_since(save_start);
                    record_timing(local_stats, "save_grid", save_seconds);

                    const size_t written_index = written_counter.fetch_add(1, std::memory_order_relaxed) + 1;
                    if (preview_every > 0 && (written_index % static_cast<size_t>(preview_every)) == 0) {
                        const auto preview_start = std::chrono::steady_clock::now();
                        #pragma omp critical(preview_image)
                        {
                            layer.draw(i, whole_slice, preview);
                            vcr::sources::writeImage(task.previewPath, vc::core::util::imageBuffer(
                                cv::Mat(slice_size, CV_8U, preview.data())).view());
                        }
                        record_timing(local_stats, "preview_image", seconds_since(preview_start));
                        ++local_stats.previewWrites;
                    }

                    const size_t written_bytes = fs::file_size(task.outPath);
                    local_stats.totalSize += written_bytes;
                    local_stats.totalSegments += grid_store.numSegments();
                    local_stats.totalBuckets += grid_store.numNonEmptyBuckets();
                    ++local_stats.written;
                    ++local_stats.processed;

                    if (debug_per_slice) {
                        const auto p = take_progress(
                            slice_done_counter, start_time, slice_progress_total);
                        log_slice_written(dir_metrics.direction, task.sliceIndex,
                            tid, p, thinning_seconds,
                            populate_seconds, save_seconds, written_bytes,
                            grid_store.numSegments(), grid_store.numNonEmptyBuckets());
                    }
                }

                run_metrics.totalProcessedAllDirs += pass_size;

                for (const auto& local_stats : thread_stats) {
                    processed += local_stats.processed;
                    dir_metrics.emptyBinary += local_stats.emptyBinary;
                    dir_metrics.emptyTrace += local_stats.emptyTrace;
                    dir_metrics.written += local_stats.written;
                    dir_metrics.previewWrites += local_stats.previewWrites;
                    total_size += local_stats.totalSize;
                    total_segments += local_stats.totalSegments;
                    total_buckets += local_stats.totalBuckets;

                    for (const auto& [name, total] : local_stats.timingTotals) {
                        dir_metrics.timingTotals[name] += total;
                        dir_metrics.timingCounts[name] += local_stats.timingCounts.at(name);
                    }
                    dir_metrics.thinningStats.accumulate(local_stats.thinningStats);
                    dir_metrics.thinningCalls += local_stats.thinningCalls;
                }
            }

            auto now = std::chrono::steady_clock::now();
            if (std::chrono::duration_cast<std::chrono::seconds>(now - last_report_time).count() >= 5) {
                last_report_time = now;
                const size_t active_processed = processed > (skipped_existing + unsampled)
                    ? (processed - skipped_existing - unsampled)
                    : 0;

                // Effort = slices that consumed wall-clock (skip-check + actual work).
                // Excludes the instant unsampled pre-count so the rate isn't inflated.
                // Active = slices we actually processed (excludes existing files too).
                // Both are tracked at run scope so ETA spans all directions consistently.
                const size_t total_effort_universe =
                    run_metrics.totalSlicesAllDirs > run_metrics.totalUnsampledAllDirs
                        ? run_metrics.totalSlicesAllDirs - run_metrics.totalUnsampledAllDirs
                        : 0;
                const size_t total_effort_done =
                    run_metrics.totalProcessedAllDirs > run_metrics.totalUnsampledAccountedAllDirs
                        ? run_metrics.totalProcessedAllDirs - run_metrics.totalUnsampledAccountedAllDirs
                        : 0;
                const size_t total_active_done =
                    total_effort_done > run_metrics.totalSkippedAllDirs
                        ? total_effort_done - run_metrics.totalSkippedAllDirs
                        : 0;

                // Rate is over the most recent reporting interval. The first sample
                // (last_sample_time == run_start_time, last_sample_*_done == 0)
                // collapses to cumulative-from-run-start, which is the only honest
                // option until we have a window to diff against.
                const auto interval_seconds =
                    std::chrono::duration_cast<std::chrono::duration<double>>(
                        now - last_sample_time).count();
                double effort_rate = 0.0;
                double active_rate = 0.0;
                if (interval_seconds > 0.0) {
                    effort_rate = (total_effort_done - last_sample_effort_done) / interval_seconds;
                    active_rate = (total_active_done - last_sample_active_done) / interval_seconds;
                }

                last_sample_time = now;
                last_sample_effort_done = total_effort_done;
                last_sample_active_done = total_active_done;

                const double eta_rate = effort_rate > 0.0 ? effort_rate : 1.0;
                const size_t remaining_effort = total_effort_universe > total_effort_done
                    ? total_effort_universe - total_effort_done
                    : 0;
                const double remaining_seconds = remaining_effort / eta_rate;

                int rem_min = static_cast<int>(remaining_seconds) / 60;
                int rem_sec = static_cast<int>(remaining_seconds) % 60;

                std::cout << dir_metrics.direction << " " << processed << "/" << num_slices
                          << " | Total " << run_metrics.totalProcessedAllDirs << "/" << run_metrics.totalSlicesAllDirs
                          << " (" << std::fixed << std::setprecision(1)
                          << (100.0 * run_metrics.totalProcessedAllDirs / run_metrics.totalSlicesAllDirs) << "%)"
                          << " @ " << std::setprecision(2) << effort_rate << " sl/s"
                          << " (active " << std::setprecision(2) << active_rate << " sl/s)"
                          << ", skipped_existing: " << skipped_existing
                          << ", unsampled: " << unsampled
                          << ", ETA: " << rem_min << "m " << rem_sec << "s";
                if (dir_metrics.written > 0) {
                    std::cout << ", avg size: " << (total_size / dir_metrics.written)
                              << ", avg segments: " << (total_segments / dir_metrics.written)
                              << ", avg buckets: " << (total_buckets / dir_metrics.written);
                }
                for (const auto& [name, total] : dir_metrics.timingTotals) {
                    const size_t count = dir_metrics.timingCounts[name];
                    if (count > 0) {
                        std::cout << ", avg " << name << ": " << (total / static_cast<double>(count)) << "s";
                    }
                }
                std::cout << std::endl;
            }
        }

        dir_metrics.processed = processed;
        dir_metrics.skippedExisting = skipped_existing;
        dir_metrics.unsampled = unsampled;
        dir_metrics.totalSize = total_size;
        dir_metrics.totalSegments = total_segments;
        dir_metrics.totalBuckets = total_buckets;
        run_metrics.directions.push_back(std::move(dir_metrics));
    }

    run_metrics.totalSeconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - total_start).count();

    if (metrics_json_path.has_value()) {
        write_metrics_json(*metrics_json_path, run_metrics);
    }

    std::cout << "Processing complete." << std::endl;
}
