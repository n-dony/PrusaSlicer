#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include "libslic3r/libslic3r.h"
#include "libslic3r/Print.hpp"
#include "libslic3r/Layer.hpp"

#include "test_data.hpp"

using namespace Slic3r;
using namespace Slic3r::Test;
using namespace Catch;

SCENARIO("PrintObject: object layer heights", "[PrintObject]") {
    GIVEN("20mm cube and default initial config, initial layer height of 2mm") {
        WHEN("generate_object_layers() is called for 2mm layer heights and nozzle diameter of 3mm") {
            Slic3r::Print print;
            Slic3r::Test::init_and_process_print({TestMesh::cube_20x20x20}, print, {
        		{ "first_layer_height", 2 },
				{ "layer_height", 		2 },
	            { "nozzle_diameter", 	3 }
	        });
            SpanOfConstPtrs<Layer> layers = print.objects().front()->layers();
            THEN("The output vector has 10 entries") {
                REQUIRE(layers.size() == 10);
            }
            AND_THEN("Each layer is approximately 2mm above the previous Z") {
                coordf_t last = 0.0;
                for (size_t i = 0; i < layers.size(); ++ i) {
                    REQUIRE((layers[i]->print_z - last) == Approx(2.0));
                    last = layers[i]->print_z;
                }
            }
        }
        WHEN("generate_object_layers() is called for 10mm layer heights and nozzle diameter of 11mm") {
            Slic3r::Print print;
            Slic3r::Test::init_and_process_print({TestMesh::cube_20x20x20}, print, {
        		{ "first_layer_height", 2 },
				{ "layer_height", 		10 },
	            { "nozzle_diameter", 	11 }
	        });
            SpanOfConstPtrs<Layer> layers = print.objects().front()->layers();
			THEN("The output vector has 3 entries") {
                REQUIRE(layers.size() == 3);
            }
            AND_THEN("Layer 0 is at 2mm") {
                REQUIRE(layers.front()->print_z == Approx(2.0));
            }
            AND_THEN("Layer 1 is at 12mm") {
                REQUIRE(layers[1]->print_z == Approx(12.0));
            }
        }
        WHEN("generate_object_layers() is called for 15mm layer heights and nozzle diameter of 16mm") {
            Slic3r::Print print;
            Slic3r::Test::init_and_process_print({TestMesh::cube_20x20x20}, print, {
        		{ "first_layer_height", 2 },
				{ "layer_height", 		15 },
	            { "nozzle_diameter", 	16 }
	        });
            SpanOfConstPtrs<Layer> layers = print.objects().front()->layers();
			THEN("The output vector has 2 entries") {
                REQUIRE(layers.size() == 2);
            }
            AND_THEN("Layer 0 is at 2mm") {
                REQUIRE(layers[0]->print_z == Approx(2.0));
            }
            AND_THEN("Layer 1 is at 17mm") {
                REQUIRE(layers[1]->print_z == Approx(17.0));
            }
        }
#if 0
        WHEN("generate_object_layers() is called for 15mm layer heights and nozzle diameter of 5mm") {
            Slic3r::Print print;
            Slic3r::Test::init_and_process_print({TestMesh::cube_20x20x20}, print, {
        		{ "first_layer_height", 2 },
				{ "layer_height", 		15 },
	            { "nozzle_diameter", 	5 }
	        });
			const std::vector<Slic3r::Layer*> &layers = print.objects().front()->layers();
			THEN("The layer height is limited to 5mm.") {
                CHECK(layers.size() == 5);
                coordf_t last = 2.0;
                for (size_t i = 1; i < layers.size(); i++) {
                    REQUIRE((layers[i]->print_z - last) == Approx(5.0));
                    last = layers[i]->print_z;
                }
            }
        }
#endif
    }
}

TEST_CASE("PrintObject: islands level with each other stay as upstream has them with continuous routes off",
    "[PrintObject]")
{
    // Two boxes of one object side by side, their lowest sides level.
    const auto box_at = [](const float x) {
        TriangleMesh mesh{make_cube(10., 10., 1.)};
        mesh.translate(x, 0.f, 0.f);
        return mesh;
    };
    for (const bool left_first : {true, false}) {
        INFO("left first " << left_first);
        TriangleMesh mesh{box_at(left_first ? 0.f : 20.f)};
        mesh.merge(box_at(left_first ? 20.f : 0.f));
        Print print;
        init_and_process_print({mesh}, print, DynamicPrintConfig::full_print_config());
        for (const Layer *layer : print.objects().front()->layers()) {
            REQUIRE(layer->lslices.size() == 2);
            // The islands are in the order of the slices they are made of, as in upstream.
            const Surfaces &surfaces{layer->regions().front()->slices().surfaces};
            REQUIRE(surfaces.size() == 2);
            for (std::size_t i = 0; i < 2; ++i)
                CHECK(layer->lslices[i].contour.points == surfaces[i].expolygon.contour.points);
        }
    }
}

TEST_CASE("PrintObject: islands level with each other are printed in one order with continuous routes on",
    "[PrintObject]")
{
    // Two boxes of one object side by side, their lowest sides level, given in both orders.
    const auto box_at = [](const float x) {
        TriangleMesh mesh{make_cube(10., 10., 1.)};
        mesh.translate(x, 0.f, 0.f);
        return mesh;
    };
    std::vector<std::vector<coord_t>> printed;
    for (const bool left_first : {true, false}) {
        INFO("left first " << left_first);
        TriangleMesh mesh{box_at(left_first ? 0.f : 20.f)};
        mesh.merge(box_at(left_first ? 20.f : 0.f));
        DynamicPrintConfig config{DynamicPrintConfig::full_print_config()};
        config.set_deserialize_strict({{"continuous_route", "half_height"}});
        Print print;
        init_and_process_print({mesh}, print, config);
        printed.emplace_back();
        for (const Layer *layer : print.objects().front()->layers()) {
            const std::vector<std::size_t> order{layer->print_order()};
            REQUIRE(order.size() == 2);
            for (const std::size_t i : order)
                printed.back().push_back(get_extents(layer->lslices[i].contour).min.x());
        }
    }
    CHECK(printed.front() == printed.back());
}
