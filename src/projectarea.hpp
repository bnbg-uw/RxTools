#pragma once

#ifndef rxtools_projectarea_h
#define rxtools_projectarea_h

#include "rxtools_pch.hpp"
#include "utilities.hpp"
#include "lmu.hpp"
#include "readProcessedFolder.hpp"

namespace rxtools {
    class ProjectArea {
    public:
        std::unique_ptr<processedfolder::ProcessedFolder> lidarDataset;
        
        lapis::VectorDataset<lapis::MultiPolygon> projectPoly;

        lapis::Raster<double> aet;
        lapis::Raster<double> cwd;
        lapis::Raster<double> tmn;

        lapis::Raster<lapis::cell_t> lmuRaster;
        lapis::Raster<lapis::cell_t> lmuIds;

        std::unordered_map<lapis::cell_t, lapis::cell_t> regionType;

        ProjectArea() = default;
        //lmu param can be moderate or steep
        ProjectArea(
            std::string lidarDatasetPath,
            std::string projectPolygonPath,
            std::string aetPath,
            std::string cwdPath,
            std::string tmnPath,
            int nThread,
            std::string lmuPath = "",
            std::string lmuParam = "moderate"
        );

        //terrain can be moderate or steep.
        //units in lidar units.
        lapis::Raster<lapis::cell_t> createLmuRasterFromTpiAndAsp(
            std::unique_ptr<processedfolder::ProcessedFolder>& lds,
            std::string terrain = "moderate"
            );

        void subdivideLmus(std::string climateClassPath, int nThread, bool noClimateClasses = false);
        int getIndex(int n);
        void divideLmusThread(int& sofar, std::mutex& mut, std::unordered_map<lapis::cell_t, int>& regionArea, lapis::Raster<lapis::cell_t>& lmus, lapis::Raster<lapis::cell_t>& newlmus, const int thisThread);

        Lmu createLmuThread(size_t& sofar, const int thisThread);

        std::vector<std::pair<lapis::Extent, TaoList>>& getTaos();

        void setTaos(lapis::lico::TaoDbhGetter<lapis::VectorDataset<lapis::MultiPolygon>> dbhGetter, int nThread, std::optional<lapis::coord_t> fixedRadiusMeters);
        void setStubTaos(std::string taoStubPath, std::optional<lapis::coord_t> fixedRadiusMeters);

    private:
        std::vector<std::pair<lapis::Extent, TaoList>> allTaos{};
        bool allTaosInit = false;
    };
}  // namespace rxtools

#endif  // !rxtools_projectarea_h