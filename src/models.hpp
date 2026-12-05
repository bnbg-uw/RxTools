#pragma once

#ifndef rxtools_models_h
#define rxtools_models_h

#include "allometry.hpp"

namespace rxtools::allometry {
    // This model will create a linear model (perhaps with transform) from height to the specified response variable.
    class UnivariateLinearModel : public Model {
    public:
        struct Transform {
            std::string name;
            std::function<double(double)> applyX;
            std::function<double(double)> applyY;
            std::function<double(double)> inverseY;
        };

        struct Parameters {
            double slope;
            double intercept;
            double rsq;
            Transform transform;
            Parameters(); //Declared inline after transforms because it needs to reference transforms::none
            Parameters(const double& s, const double& i, const Transform& t, const double& r) :
                slope(s), intercept(i), rsq(r), transform(t) {}
        };

        Parameters parameters;
        double predict(double x, const lapis::Unit& thisUnit, const lapis::Unit& returnUnit) const;


    protected:
        virtual std::vector<Transform> candidateTransforms() const = 0;
        void fitBestFromCandidateTransforms(const std::vector<double>& y, const std::vector<double>& x);
        Parameters calcModel(std::vector<double> y, std::vector<double> x, const Transform& tr) const;
        virtual void print(std::ostream& os) const;

    };

    namespace transforms {
        inline const UnivariateLinearModel::Transform none{
            "None",
            [](double x) { return x; },
            [](double y) { return y; },
            [](double y) { return y; }
        };
        inline const UnivariateLinearModel::Transform square{
            "Square",
            [](double x) { return x; },
            [](double y) { return y * y; },
            [](double y) { return std::sqrt(y); }
        };
        inline const UnivariateLinearModel::Transform cube{
            "Cube",
            [](double x) { return x; },
            [](double y) { return y * y * y; },
            [](double y) { return std::cbrt(y); }
        };
        inline const UnivariateLinearModel::Transform power{
            "Power (log-log)",
            [](double x) { return std::log(x); },
            [](double y) { return std::log(y); },
            [](double y) { return std::exp(y); }
        };
        inline const UnivariateLinearModel::Transform sqrt{
            "Square-root",
            [](double x) { return x; },
            [](double y) { return std::sqrt(y); },
            [](double y) { return y * y; }
        };
        inline const UnivariateLinearModel::Transform curt{
            "Cube-root",
            [](double x) { return x; },
            [](double y) { return std::cbrt(y); },
            [](double y) { return y * y * y; }
        };
        inline const UnivariateLinearModel::Transform log{
            "Log",
            [](double x) { return x; },
            [](double y) { return std::log(y); },
            [](double y) { return std::exp(y); }
        };
    }

    inline UnivariateLinearModel::Parameters::Parameters()
        : slope(0), intercept(0), rsq(0), transform(transforms::none) {
    }

    class DbhModel : public UnivariateLinearModel {
    public:
        DbhModel() {};
        DbhModel(const double& slope, const double& intercept, const Transform& transform, const double& rsq,
            const lapis::Unit& heightUnit, const lapis::Unit& diameterUnit);
        DbhModel(const std::vector<double>& heights, const std::vector<double>& diameters,
            const lapis::Unit& heightUnit, const lapis::Unit& diameterUnit,
            std::optional<Transform> transform = std::nullopt);
    protected:
        std::vector<Transform> candidateTransforms() const override;
    };

    class CrownModel : public UnivariateLinearModel {
    public:
        CrownModel() {};
        CrownModel(const double& slope, const double& intercept, const Transform& transform, const double& rsq,
            const lapis::Unit& heightUnit, const lapis::Unit& crownUnit);
        CrownModel(const std::vector<double>& heights, const std::vector<double>& crowns,
            const lapis::Unit& heightUnit, const lapis::Unit& crownUnit,
            std::optional<Transform> transform = std::nullopt);
    protected:
        std::vector<Transform> candidateTransforms() const override;
    };

    class BiomassModel : public UnivariateLinearModel {
    public:
        BiomassModel() {};
        BiomassModel(const double& slope, const double& intercept, const Transform& transform, const double& rsq,
            const lapis::Unit& heightUnit, const lapis::Unit& biomassUnit);
        BiomassModel(const std::vector<double>& heights, const std::vector<double>& biomasses,
            const lapis::Unit& heightUnit, const lapis::Unit& biomassUnit,
            std::optional<Transform> transform = std::nullopt);
    protected:
        std::vector<Transform> candidateTransforms() const override;
    };


    struct FastFuels {
    public:
        bool init = false;

        FastFuels() {};
        FastFuels(const FIATreeList& treeList);

        //assumes meter as input and output?
        //i'm going to leave this unfinished and return to it if it ever shows up again... here's a useful snippet from an email
        //"We calculate CBH as CBH = HT * CR where CR is the Compacted Crown Ratio in the FIA database.
        //There's a brief description of the quantity on page 185 (3-16) in the FIA DB documentation."
        double predictCbh(const double& height);

        int assignSpecies(const double& x, const double& y);

    private:
        std::vector<int> spcdWeights;
        std::hash<double> spcdHash;
        CrownModel cr;
    };


    using UniqueModel = std::unique_ptr<UnivariateLinearModel>;
    using AllometryRaster = lapis::Raster <UniqueModel>;

    template<class MODEL, class T>
    AllometryRaster calculateAllometryOverAOI(lapis::Raster<T> r, FIAReader reader, std::string responseName, lapis::Unit responseUnit, std::optional<double> minThreshold, std::optional<UnivariateLinearModel::Transform> transform, int nthread) {
        lapis::coord_t oneKm = 1000;
        lapis::coord_t tenKm = oneKm * 10;

        oneKm = lapis::linearUnitPresets::meter.convertOneFromThis(oneKm, r.crs().getXYLinearUnits());
        lapis::Alignment allometryAlign = lapis::Alignment(r, 0, 0, oneKm, oneKm);
        AllometryRaster out(allometryAlign);

        std::vector<bool> inAOI(allometryAlign.ncell(), false);


        reader.makePlotTreeMap({ responseName });
        reader.limitByExtent(allometryAlign);
        auto genericTreeList = reader.collapsePlotTreeMap();
        std::vector<double> genHt = genericTreeList.height;
        auto genResponse = genericTreeList.get(responseName);

        for (double& v : genResponse) {
            if (minThreshold.has_value() && v < minThreshold.value()) {
                v = minThreshold.value();
            }
        }

        MODEL genericModel(
            genHt,
            genResponse,
            lapis::linearUnitPresets::internationalFoot,
            responseUnit,
            transform
        );

        auto doOneAllometryCell = [&](lapis::cell_t cell) {
            FIAReader cellReader = reader;
            lapis::Extent cellExtent = allometryAlign.extentFromCell(cell);
            bool hasAnyData = false;
            for (lapis::cell_t maskCell : lapis::CellIterator(r, cellExtent, lapis::SnapType::out)) {
                auto maskValue = r.atCellUnsafe(maskCell);
                if (maskValue.has_value()) {
                    hasAnyData = true;
                    break;
                }
            }

            inAOI[cell] = hasAnyData;
            if (!hasAnyData) {
                return;
            }

            lapis::Extent buffer = lapis::bufferExtent(cellExtent, tenKm);
            cellReader.limitByExtent(buffer);
            if (cellReader.plots.empty()) {
                return;
            }

            FIATreeList treeList = cellReader.collapsePlotTreeMap();
            auto ht = treeList.height;
            if (ht.size() < 100) {
                return;
            }

            auto response = treeList.get(responseName);
            for (double& v : response) {
                if (minThreshold.has_value() && v < minThreshold.value()) {
                    v = minThreshold.value();
                }
            }
            UniqueModel model = std::make_unique<MODEL>(
                ht,
                response,
                lapis::linearUnitPresets::internationalFoot,
                responseUnit,
                transform
            );
            double rsq = model->parameters.rsq;
            if (rsq < 0.5) {
                #pragma omp critical
                {
                    std::cout << "Warning: R^2 for " + responseName + " model in cell " + std::to_string(cell) + " is low: " + std::to_string(rsq) + " (" + std::to_string(ht.size()) + " trees over " + std::to_string(cellReader.plots.size()) + " plots)\n";
                }
            }
            out[cell].value() = std::move(model);
            out[cell].has_value() = true;
            };

        #pragma omp parallel for num_threads(nthread)
        for (lapis::cell_t cell = 0; cell < allometryAlign.ncell(); ++cell) {
            doOneAllometryCell(cell);
        }

        // Fill NA models.
        std::vector<bool> validModel(allometryAlign.ncell(), false);
        for (lapis::cell_t cell : lapis::CellIterator(allometryAlign)) {
            validModel[cell] = out[cell].has_value();
        }

        // Nibble failed cells from original successful cells
        int maxNibbleDistance = 5;
        for (lapis::cell_t cell : lapis::CellIterator(allometryAlign)) {

            if (!inAOI[cell] || validModel[cell]) {
                continue;
            }
                
            auto row = allometryAlign.rowFromCell(cell);
            auto col = allometryAlign.colFromCell(cell);

            lapis::cell_t nearestCell;
            bool found = false;

            for (int d = 1; d <= maxNibbleDistance && !found; ++d) {

                for (int dr = -d; dr <= d && !found; ++dr) {
                    for (int dc = -d; dc <= d; ++dc) {

                        if (std::max(std::abs(dr), std::abs(dc)) != d) {
                            continue;
                        }

                        int nr = row + dr;
                        int nc = col + dc;

                        if (
                            nr < 0 ||
                            nc < 0 ||
                            nr >= allometryAlign.nrow() ||
                            nc >= allometryAlign.ncol()
                            ) {
                            continue;
                        }

                        lapis::cell_t candidate =
                            allometryAlign.cellFromRowCol(nr, nc);

                        if (!validModel[candidate]) {
                            continue;
                        }

                        nearestCell = candidate;
                        found = true;
                        break;
                    }
                }
            }

            if (found) {
                out[cell].value() =
                    std::make_unique<MODEL>(
                        *static_cast<MODEL*>(out[nearestCell].value().get())
                    );
                out[cell].has_value() = true;
            }
            else {
                out[cell].value() =
                    std::make_unique<MODEL>(genericModel);
                out[cell].has_value() = true;
            }
        }
        return out;
    }
} // namespace rxtools::allometry


#endif // !rxtools_models_h