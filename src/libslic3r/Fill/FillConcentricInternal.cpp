#include "FillConcentricInternal.hpp"
#include "FillConcentric.hpp"
#include "../ClipperUtils.hpp"
#include "../ExtrusionEntityCollection.hpp"
#include "../ShortestPath.hpp"
#include "../VariableWidth.hpp"
#include <memory>

namespace Slic3r {

static void concentric_extrusions(const ExPolygons &areas, const FillParams &params, const Flow &flow,
                                  coord_t seam_gap, ExtrusionEntitiesPtr &out)
{
    ThickPolylines paths;
    for (const ExPolygon &area : areas)
        concentric_fill_paths(to_polygons(area), params, params.flow.scaled_spacing(), seam_gap, paths);
    if (paths.empty())
        return;

    if (params.fill_order == SurfaceFillOrder::Default)
        reorder_by_shortest_traverse(paths);
    auto collection = std::make_unique<ExtrusionEntityCollection>();
    collection->no_sort = true;
    variable_width(paths, params.extrusion_role, flow, collection->entities);
    if (!collection->empty())
        out.push_back(collection.release());
}

void FillConcentricInternal::fill_surface_extrusion(const Surface*, const FillParams &params, ExtrusionEntitiesPtr &out)
{
    concentric_extrusions(no_overlap_expolygons, params, params.flow.with_spacing(float(spacing)), loop_clipping, out);
}

void FillConcentricInternal::fill_empty_surface(const ExPolygons &areas, const FillParams &params, ExtrusionEntitiesPtr &out)
{
    // A shifted grid can miss an entire narrow surface. Only try a path
    // where a minimum-width bead fits, using the original outline and holes.
    const double min_width = scale_(0.85 * params.flow.nozzle_diameter());
    ExPolygons printable;
    for (const auto &area : areas)
        if (!offset_ex(area, -0.5 * min_width).empty())
            printable.push_back(area);
    concentric_extrusions(printable, params, params.flow, 0, out);
}

} // namespace Slic3r
