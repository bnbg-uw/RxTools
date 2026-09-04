#include "projectarea.hpp"

namespace rxtools {
    ProjectArea::ProjectArea(std::string lidarDatasetPath, std::string projectPolygonPath, std::string aetPath, std::string cwdPath, std::string tmnPath, int nThread, std::string lmuPath, std::string lmuParam) {
        lidarDataset = processedfolder::readProcessedFolder(lidarDatasetPath);

        processedfolder::LapisFolder* isSupported = dynamic_cast<processedfolder::LapisFolder*>(lidarDataset.get());
        if (!isSupported) {
            std::cerr << "Watershed polygons currently only supported for Lapis processed folders. Aborting.\n";
            throw std::runtime_error("Unsupported processed folder type");
        }

        try {
            projectPoly = lapis::VectorDataset<lapis::MultiPolygon>(projectPolygonPath);
        }
        catch (const std::exception& e) {
            std::cerr << "Error reading project polygon: " << e.what() << "\n";
            throw;
        }
        if (!projectPoly.crs().isConsistent(lidarDataset->crs()))
            projectPoly.projectInPlace(lidarDataset->crs());

        auto mr = lidarDataset->maskRaster();
        if (!mr) {
            std::cerr << "No mask raster available in projectarea construction. Aborting.\n";
            throw std::runtime_error("No mask raster available in projectarea construction");
        }

        lapis::Raster<int> mask;
        try {
            mask = lapis::Raster<int>(mr.value().string());
        }
        catch (const std::exception& e) {
            std::cerr << "Error reading mask raster: " << e.what() << "\n";
            throw;
        }

        mask = lapis::cropRaster(mask, projectPoly.extent(), lapis::SnapType::out);

        std::cout << "\t\tReading and resampling climate layers...";

        try {
            aet = lapis::Raster<double>(aetPath);
            cwd = lapis::Raster<double>(cwdPath);
            tmn = lapis::Raster<double>(tmnPath);
        }
        catch (const std::exception& e) {
            std::cerr << "Error reading climate layers. Aborting.\n";
            throw;
        }
        aet = lapis::resampleRaster(aet, mask, lapis::ExtractMethod::bilinear);
        cwd = lapis::resampleRaster(cwd, mask, lapis::ExtractMethod::bilinear);
        tmn = lapis::resampleRaster(tmn, mask, lapis::ExtractMethod::bilinear);
        std::cout << tmnPath << "\n";

        if (lmuPath.empty()) {
            std::cout << "\t\tCreating LMU's:\n";
            lmuRaster = createLmuRasterFromTpiAndAsp(lidarDataset, lmuParam);
            lmuIds = lapis::connectedComponents(lmuRaster, false);
            std::cout << "\t\tLMU creation done!\n";
        }
        else {
            // check extents etc...
            std::cout << "\t\tReading LMU raster...";
            try {
                lmuRaster = lapis::Raster<lapis::cell_t>(lmuPath);
            }
            catch (const std::exception& e) {
                std::cerr << "Error reading LMU raster: " << e.what() << "\n";
                throw;
            }
            if (!lmuRaster.crs().isConsistent(mask.crs()))
                lmuRaster = lapis::resampleRaster(lmuRaster, mask, lapis::ExtractMethod::near);
            else {
                lmuRaster = lapis::extendRaster(lmuRaster, mask, lapis::SnapType::out);
                lmuRaster = lapis::cropRaster(lmuRaster, mask, lapis::SnapType::out);
            }
            lmuRaster.mask(mask);
            lmuRaster = lapis::trimRaster(lmuRaster);
            lmuIds = lapis::connectedComponents(lmuRaster, false);
            std::cout << " Done!\n";
        }

        std::cout << "\t\tCreating regiontype map..\n";
        for (lapis::cell_t c = 0; c < lmuIds.ncell(); ++c) {
            if (lmuIds[c].has_value()) {
                regionType.emplace(lmuIds[c].value(), lmuRaster[c].value());
            }
        }

        std::cout << "\t\tProject Area Construction done.\n";
    }
    
    Lmu ProjectArea::createLmuThread(size_t& sofar, const int thisThread) {
        lapis::cell_t id = std::next(regionType.begin(), sofar)->first;
        lapis::cell_t type = std::next(regionType.begin(), sofar)->second;
        
        //std::cout << "\t Creating lmu " + std::to_string(sofar + 1) + "/" + std::to_string(regionType.size()) + " " + std::to_string(id) + " on thread " + std::to_string(thisThread) + "\n";
        auto r = lmuIds;
        for (lapis::cell_t c = 0; c < r.ncell(); ++c) {
            if (r[c].value() != id) {
                r[c].has_value() = false;
            }
        }
        r = lapis::trimRaster(r);
        return Lmu(r, static_cast<LmuType>(type));
    }

    lapis::Raster<lapis::cell_t> ProjectArea::createLmuRasterFromTpiAndAsp(
        std::unique_ptr<processedfolder::ProcessedFolder>& lds,
        std::string terrain
    ) {
        double ridgeSep, canyonSep;

        int expSize = 0;
        if (terrain == "steep") {
            ridgeSep = 25; //ridges
            canyonSep = 20; //canyons
        }
        else {
            ridgeSep = 15;
            canyonSep = 14;
        }

        double ridgeArea = 20000;
        double canyonArea = 40000;
        auto convFactor = lapis::linearUnitPresets::meter.convertOneToThis(1, lds->units());
        if (lds->units() != lapis::linearUnitPresets::meter) {
            ridgeArea /= (convFactor * convFactor);
            canyonArea /= (convFactor * convFactor);
        }

        std::cout << "\t\t\tTPI\n";
        int tpiDist = 500;
        int aspDist = 135;
        // create ridge groups
        auto tpiPath = lds->tpi(tpiDist, lapis::linearUnitPresets::meter);
        if (!tpiPath) {
            std::cerr << "TPI path not found for distance " << tpiDist << ". Aborting.\n";
            throw std::runtime_error("TPI path not found");
        }
        auto tpi = lapis::Raster<double>(tpiPath.value().string());
        tpi = lapis::cropRaster(tpi, aet, lapis::SnapType::out);
        tpi.maskByVector(projectPoly);
        if (lds->type() == processedfolder::RunType::fusion) {
            tpi = tpi / 100; //technically, tpi needs to be converted to metric if elevation is in feet, but thats a you problem later...
        }

        auto aspPath = lds->aspect(aspDist, lapis::linearUnitPresets::meter);
        if (!aspPath) {
            std::cerr << "Aspect path not found for distance " << aspDist << ". Aborting.\n";
            throw std::runtime_error("Aspect path not found");
        }
        auto aspect = lapis::Raster<double>(aspPath.value().string());
        aspect = lapis::cropRaster(aspect, aet, lapis::SnapType::out);
        aspect.maskByVector(projectPoly);

        auto ridge = tpi > ridgeSep;
        for (lapis::cell_t c = 0; c < ridge.ncell(); ++c) {
            if (!ridge[c].value()) {
                ridge[c].has_value() = false;
            }
        }
        auto ridgeGroup = lapis::connectedComponents(ridge, false);
        // Get unique names of ridges, then remove ridges smaller than min patch size.
        double cellArea = tpi.xres() * tpi.yres();
        int nCellArea = (int)(ridgeArea / cellArea);
        std::unordered_map<lapis::cell_t, int> regionArea;
        for (lapis::cell_t c = 0; c < ridgeGroup.ncell(); ++c) {
            if (ridgeGroup[c].has_value()) {
                regionArea.emplace(ridgeGroup[c].value(), 0);
                ++regionArea[ridgeGroup[c].value()];
            }
        }
        for (lapis::cell_t c = 0; c < ridgeGroup.ncell(); ++c) {
            if (regionArea[ridgeGroup[c].value()] < nCellArea) {
                ridgeGroup[c].has_value() = false;
            }
        }
        std::cout << "\t\t\tRidges identified.\n";

        //create canyon groups
        auto canyon = tpi < -canyonSep;
        for (lapis::cell_t c = 0; c < canyon.ncell(); ++c) {
            if (!canyon[c].value()) {
                canyon[c].has_value() = false;
            }
        }
        auto canyonGroup = lapis::connectedComponents(canyon, false);
        //get unique names of ridge the remove ridge
        cellArea = canyon.xres() * canyon.yres();
        nCellArea = (int)(canyonArea / cellArea);
        regionArea.clear();
        for (lapis::cell_t c = 0; c < canyonGroup.ncell(); ++c) {
            if (canyonGroup[c].has_value()) {
                regionArea.emplace(canyonGroup[c].value(), 0);
                ++regionArea[canyonGroup[c].value()];
            }
        }
        for (lapis::cell_t c = 0; c < canyonGroup.ncell(); ++c) {
            if (regionArea[canyonGroup[c].value()] < nCellArea) {
                canyonGroup[c].has_value() = false;
            }
        }
        std::cout << "\t\t\tValley bottoms identified.\n";


        // Calculate slope position
        lapis::Raster<int> spos{ (lapis::Alignment)tpi };
        for (lapis::cell_t i = 0; i < spos.ncell(); ++i) {
            //canyon = 0
            //ridge = 1
            //slope = 2
            if (canyonGroup[i].has_value()) {
                spos[i].value() = 0; // canyon
            }
            else if (ridgeGroup[i].has_value()) {
                spos[i].value() = 1; // ridge
            }
            else {
                spos[i].value() = 2; // slope
            }
            spos[i].has_value() = true;
        }
        std::cout << "\t\t\tSlope position identified.\n";

        // Code aspect, ready to be put into output lmu raster.
        lapis::Raster<int> aspectClassified{ (lapis::Alignment)aspect };
        for (lapis::cell_t i = 0; i < aspect.ncell(); ++i) {
            if (aspect[i].has_value()) {
                aspectClassified[i].has_value() = true;
                if ((aspect[i].value() >= 315 && aspect[i].value() <= 360) ||
                    (aspect[i].value() >= 0 && aspect[i].value() < 135)) {
                    aspectClassified[i].value() = 2; // Northeasterly.
                }
                else {
                    aspectClassified[i].value() = 3; // Southwesterly.
                }
            }
        }
        std::cout << "\t\t\tAspect identified.\n";


        //propagate LMUs
        //canyon = 0
        //ridge = 1
        //NE facing = 2
        //SW facing = 3
        lapis::Raster<lapis::cell_t> lmu{ (lapis::Alignment)aspect };
        for (lapis::cell_t i = 0; i < lmu.ncell(); ++i) {
            if (aspect[i].has_value()) {
                lmu[i].has_value() = true;
                if (spos[i].value() == 0 || spos[i].value() == 1) {
                    lmu[i].value() = spos[i].value();
                }
                else {
                    lmu[i].value() = aspectClassified[i].value();
                }
            }
        }
        std::cout << "\t\t\tFirst pass LMU's identified. Beginning post-processing.\n";

        ///------------------
        // LMU post processing.
        //--------------------
        // select large lmu's as seeds.
        auto lmuGrp = lapis::connectedComponents(lmu, false);
        cellArea = canyon.xres() * canyon.yres();
        nCellArea = (int)(canyonArea / cellArea); // canyon area cutoff ~10acres, which is our lmu cutoff.
        regionArea.clear();
        for (lapis::cell_t c = 0; c < lmuGrp.ncell(); ++c) {
            if (lmuGrp[c].has_value()) {
                regionArea.emplace(lmuGrp[c].value(), 0);
                ++regionArea[lmuGrp[c].value()];
            }
        }
        for (lapis::cell_t c = 0; c < lmuGrp.ncell(); ++c) {
            if (regionArea[lmuGrp[c].value()] < nCellArea) {
                lmuGrp[c].has_value() = false;
            }
        }
        std::cout << "\t\t\tLarge lmu's identified (connected components created). Nibbling small lmu's into larger lmu's\n";

        //max dist needed to look would be radius of the circle representing the largest removable LMU.
        //a = pi*r^2, I'm not dividing by pi to leave buffer.
        auto lmuNibble = lapis::nibble(lmu, lmuGrp);
        lmuNibble = lapis::trimRaster(lmuNibble);
        std::cout << "\t\t\tNibbling done.\n";
        return lmuNibble;
    }

    void ProjectArea::subdivideLmus(std::string climateClassPath, int nThread, bool noClimateClasses) {
        if (!noClimateClasses) {
            auto cc = lapis::Raster<int>(climateClassPath);
            cc = lapis::resampleRaster(cc, lmuIds, lapis::ExtractMethod::near);

            bool climateHasValues = false;
            for (lapis::cell_t cell : lapis::CellIterator(cc)) {
                if (cc.atCellUnsafe(cell).has_value()) {
                    climateHasValues = true;
                    break;
                }
            }

            if (!climateHasValues) {
                std::cerr << "Climate raster has no intersection with LMUs. Aborting. Run with --noClimateClasses to skip this step.\n";
                throw std::runtime_error("Climate raster has no values");
            }


            lmuIds = lmuIds * 100;
            lmuIds = lmuIds + cc;
            std::cout << "climate done \n";
        }

        std::unordered_map<lapis::cell_t, int> regionArea;
        for (lapis::cell_t c = 0; c < lmuIds.ncell(); ++c) {
            if (lmuIds[c].has_value()) {
                regionArea.emplace(lmuIds[c].value(), 0);
                ++regionArea[lmuIds[c].value()];
            }
        }

        auto newlmus = lmuIds;
        std::cout << "threading\n";
        std::mutex mut{};
        int sofar = 0;
        std::vector<std::thread> threads{};
        auto threadFunc = [&](int i) { divideLmusThread(sofar, mut, regionArea, lmuIds, newlmus, i); };
        for (int i = 0; i < nThread; ++i) {
            threads.push_back(std::thread(threadFunc, i));
        }
        for (int i = 0; i < nThread; ++i) {
            threads[i].join();
        }
        std::cout << "threading done\n";
        regionType.clear();
        for (lapis::cell_t c = 0; c < newlmus.ncell(); ++c) {
            if (newlmus[c].has_value()) {
                regionType.emplace(newlmus[c].value(), lmuRaster[c].value());
            }
        }
        auto nCellArea = 300; // canyon area cutoff ~10acres, which is our lmu cutoff.
        regionArea.clear();
        auto mask = newlmus;
        for (lapis::cell_t c = 0; c < newlmus.ncell(); ++c) {
            if (newlmus[c].has_value()) {
                regionArea.emplace(newlmus[c].value(), 0);
                ++regionArea[newlmus[c].value()];
            }
        }
        for (lapis::cell_t c = 0; c < newlmus.ncell(); ++c) {
            if (regionArea[newlmus[c].value()] < nCellArea) {
                mask[c].has_value() = false;
            }
        }
        auto lmuNibble = lapis::nibble(newlmus, mask);
        lmuIds = lmuNibble;
    }

    int ProjectArea::getIndex(int n) {
        static int i = 0;
        static std::mutex mut;
        std::scoped_lock lock{ mut };
        auto out = i;
        i = i + n;
        return out;
    }

    void ProjectArea::divideLmusThread(int& sofar, std::mutex& mut, std::unordered_map<lapis::cell_t, int>& regionArea, lapis::Raster<lapis::cell_t>& lmus, lapis::Raster<lapis::cell_t>& newlmus, const int thisThread) {
        size_t nLmu = regionArea.size();
        while (true) {
            mut.lock();
            int i = sofar;
            ++sofar;
            mut.unlock();
            if (i >= nLmu)
                break;
            lapis::cell_t id = std::next(regionArea.begin(), i)->first;
            int area = std::next(regionArea.begin(), i)->second;

            // 650 cells = 150 acre unit which is max operational size according to jacob baker at stanislaus nf.
            // integer math to avoid casting between double and int which is why we add 649 to area.
            int k = (area + 649) / 650; 

            if (k > 1) {
                std::cout << "Thread " + std::to_string(thisThread) + " starting lmu subdivision " + std::to_string(i) + "/" + std::to_string(nLmu) + "\n";
                auto kMeans = utilities::Kmeans(k, 100);
                std::vector<utilities::Kpoint> allPoints;
                for (lapis::cell_t j = 0; j < lmus.ncell(); ++j) {
                    if (lmus[j].has_value() && lmus[j].value() == id) {
                        allPoints.push_back(utilities::Kpoint(lmus.xFromCell(j), lmus.yFromCell(j), j));
                    }
                }
                kMeans.run(allPoints);
                auto idx = getIndex(k);
                for (size_t j = 0; j < allPoints.size(); ++j) {
                    newlmus[allPoints[j].cell].value() = idx + allPoints[j].clusterid;
                }
            }
            else {
                auto idx = getIndex(1);
                for (lapis::cell_t c = 0; c < newlmus.ncell(); ++c) {
                    if (newlmus[c].has_value() && newlmus[c].value() == id) {
                        newlmus[c].value() = idx;
                    }
                }
            }
        }
    }

    // guaranteed to be tiles that overlap project poly, but taos outside project poly will not be cropped out.
    std::vector<std::pair<lapis::Extent, TaoList>>& ProjectArea::getTaos() {
        if (allTaosInit) {
            return allTaos;
        }
        else {
            throw std::runtime_error("alltaos access before alltaos init.");
        }
    }

    void ProjectArea::setTaos(lapis::lico::TaoDbhGetter<lapis::VectorDataset<lapis::MultiPolygon>> dbhGetter, int nThread, std::optional<lapis::coord_t> fixedRadiusMeters) {
        if (allTaosInit)
            throw std::runtime_error("Taos have already been initialized");

        lapis::coord_t fixedRadius = -1;
        if (fixedRadiusMeters.has_value()) {
            fixedRadius = lapis::linearUnitPresets::meter.convertOneFromThis(fixedRadiusMeters.value(), lidarDataset->units());
        }
        auto radiusGetter = fixedRadiusMeters ? lapis::lico::FixedRadius<lapis::VectorDataset<lapis::MultiPolygon>>(fixedRadius) :
            lidarDataset->radiusGetterPolygon();

        rxtools::TaoGetters<lapis::VectorDataset<lapis::MultiPolygon>> getters = rxtools::TaoGetters<lapis::VectorDataset<lapis::MultiPolygon>>(
            lapis::lico::alwaysAdd<lapis::VectorDataset<lapis::MultiPolygon>>,
            lidarDataset->coordGetterPolygon(),
            lidarDataset->heightGetterPolygon(),
            radiusGetter,
            lidarDataset->areaGetterPolygon(),
            //TODO: at some point it would be good to not implicitly assume height units are not in meters.
            dbhGetter
        );

        std::vector<std::pair<lapis::Extent, TaoList>> pts{};
        #pragma omp parallel for num_threads(nThread)
        for (int i = 0; i < lidarDataset->nTiles(); i++) {
            std::cout << "Adding tile " + std::to_string(i) + "/" + std::to_string(lidarDataset->nTiles()) + " on thread " + std::to_string(omp_get_thread_num()) + ". Current ntaos: " + std::to_string(pts.size()) + "\n";
            auto e = lidarDataset->extentByTile(i);
            if (!e.has_value())
                continue;
            if (!e.value().overlaps(projectPoly.extent()))
                continue;
            if (!lidarDataset->watershedPolygons(i).has_value())
                continue;

            auto path = lidarDataset->watershedPolygons(i);
            if (!path) {
                std::cerr << "No watershed polygons for tile " << i << ". Skipping.\n";
                continue;
            }
            auto d = lapis::VectorDataset<lapis::MultiPolygon>(lidarDataset->watershedPolygons(i).value().string());

            #pragma omp critical
            {
                pts.push_back(std::make_pair(e.value(), TaoList(d, getters)));
            }
        }
        allTaos = pts;
        allTaosInit = true;
    }

    void ProjectArea::setStubTaos(std::string taoStubPath, std::optional<lapis::coord_t> fixedRadiusMeters) {
        if (allTaosInit)
            throw std::runtime_error("Taos have already been initialized");

        lapis::coord_t fixedRadius = -1;
        if (fixedRadiusMeters.has_value()) {
            fixedRadius = lapis::linearUnitPresets::meter.convertOneFromThis(fixedRadiusMeters.value(), lidarDataset->units());
        }

        auto coordGetter = [](const lapis::ConstFeature<lapis::Point>& ft)->lapis::CoordXY {
            return { ft.getGeometry().x(), ft.getGeometry().y()};
            };
        auto heightGetter = [](const lapis::ConstFeature<lapis::Point>& ft)->double {
            return ft.getNumericField<lapis::coord_t>("height");
            };
        auto areaGetter = [](const lapis::ConstFeature<lapis::Point>& ft)->double {
            return ft.getNumericField<lapis::coord_t>("area");
            };

        std::function<lapis::coord_t(const lapis::ConstFeature<lapis::Point>&)> radiusGetter;
        if (fixedRadiusMeters) {
            radiusGetter =
                lapis::lico::FixedRadius<lapis::VectorDataset<lapis::Point>>(fixedRadius);
        }
        else {
            radiusGetter =
                [ag = areaGetter](const lapis::ConstFeature<lapis::Point>& ft) -> lapis::coord_t {
                return sqrt(ag(ft) / M_PI);
                };
        }

        auto dbhGetter = [](const lapis::ConstFeature<lapis::Point>& ft)->double {
            return ft.getNumericField<lapis::coord_t>("dbh");
            };

        rxtools::TaoGetters<lapis::VectorDataset<lapis::Point>> getters = rxtools::TaoGetters<lapis::VectorDataset<lapis::Point>>(
            lapis::lico::alwaysAdd<lapis::VectorDataset<lapis::Point>>,
            coordGetter,
            heightGetter,
            radiusGetter,
            areaGetter,
            //TODO: at some point it would be good to not implicitly assume height units are not in meters.
            dbhGetter
        );

        std::vector<std::pair<lapis::Extent, TaoList>> pts{};
        try {
            auto d = lapis::VectorDataset<lapis::Point>(taoStubPath);
            pts.push_back(std::make_pair(d.extent(), TaoList(d, getters)));
        }
        catch (const std::exception& e) {
            std::cerr << "Error reading tao stub: " << e.what() << "\n";
            throw;
        }
        allTaos = pts;
        allTaosInit = true;
    }
}