package analysis;

import core.Polymer;
import core.Vector;
import java.io.IOException;
import java.util.List;
import java.util.Map;
import java.util.concurrent.*;
import static core.FileUtils.readDumpFile;
import static core.FileUtils.timestepFromPath;

public class MSD_MON {
    public Map<Integer, Double> calcMsd(List<String> filePaths, int nn) {
        ConcurrentMap<Integer, Double> msdSums = new ConcurrentHashMap<>();
        ConcurrentMap<Integer, Integer> counts = new ConcurrentHashMap<>();
        int nThreads = Runtime.getRuntime().availableProcessors();
        ExecutorService executor = Executors.newFixedThreadPool(nThreads);

        for (int i = 0; i < filePaths.size(); i++) {
            for (int j = i + 1; j < filePaths.size(); j++) {
                final int index_i = i;
                final int index_j = j;
                
                executor.submit(() -> {
                    try {
                        List<Polymer> snapshot_i = readDumpFile(filePaths.get(index_i), nn);
                        List<Polymer> snapshot_j = readDumpFile(filePaths.get(index_j), nn);

                        if (snapshot_i.isEmpty() || snapshot_j.isEmpty()) return;

                        // Timesteps come from the dump file names (dump.<step>.txt)
                        int t_i = timestepFromPath(filePaths.get(index_i));
                        int t_j = timestepFromPath(filePaths.get(index_j));
                        int dt = Math.abs(t_j - t_i);

                        double currentMsdSum = 0.0;
                        int currentCount = 0;
                        for (int c = 0; c < snapshot_i.size(); c++) {
                            for (int p = 0; p < nn; p++) {
                                Vector pos_i = snapshot_i.get(c).getMonomers().get(p).getPosition();
                                Vector pos_j = snapshot_j.get(c).getMonomers().get(p).getPosition();
                                currentMsdSum += pos_j.sub(pos_i).dot(pos_j.sub(pos_i));
                                currentCount++;
                            }
                        }
                        msdSums.merge(dt, currentMsdSum, Double::sum);
                        counts.merge(dt, currentCount, Integer::sum);
                    } catch (IOException e) {
                        // File reading error, skip this pair
                    }
                });
            }
        }

        executor.shutdown();
        try {
            executor.awaitTermination(Long.MAX_VALUE, TimeUnit.NANOSECONDS);
        } catch (InterruptedException e) {
            e.printStackTrace();
        }

        ConcurrentSkipListMap<Integer, Double> finalMsd = new ConcurrentSkipListMap<>();
        for (int dt : msdSums.keySet()) {
            finalMsd.put(dt, msdSums.get(dt) / counts.get(dt));
        }
        return finalMsd;
    }
}
