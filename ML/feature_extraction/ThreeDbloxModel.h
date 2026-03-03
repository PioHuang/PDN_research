#ifndef THREE_DBLOX_MODEL_H
#define THREE_DBLOX_MODEL_H

#include <string>
#include <unordered_map>
#include <vector>

using std::string;
using std::unordered_map;
using std::vector;

struct Point2D
{
    double x = 0.0;
    double y = 0.0;
};

struct Polygon2D
{
    vector<Point2D> points;
};

struct GridDef
{
    double pitch = 0.0;
};

struct NetDef
{
    string name;
    double voltage = 0.0;
};

struct PixelModelDef
{
    string name;
    string type;
    double rx = 0.0;
    double ry = 0.0;
    double rz = 0.0;
};

struct BumpTypeDef
{
    string name;
    double bumpSize = 0.0;
    double throughViaSize = 0.0;
    string bumpSubcktPath;
    string bumpSubcktName;
};

struct BumpInstance
{
    string name;
    string type;
    string net;
    Point2D loc;
};

struct VoltageArea
{
    string name;
    string net;
    string pixelModel;
    double power = 0.0;
    Polygon2D region;
};

struct RegionDef
{
    string name;
    Polygon2D shape;
    string bmapPath;
    string pmapPath;
};

struct DieDef
{
    string name;
    double width = 0.0;
    double height = 0.0;
    vector<RegionDef> regions;
    vector<BumpInstance> bumps;
};

struct ThreeDbloxDesign
{
    GridDef grid;
    DieDef die;
    unordered_map<string, NetDef> nets;
    unordered_map<string, PixelModelDef> pixelModels;
    unordered_map<string, BumpTypeDef> bumpTypes;
    vector<VoltageArea> voltageAreas;

    NetDef *getNet(const string &name)
    {
        auto it = nets.find(name);
        return it == nets.end() ? nullptr : &it->second;
    }

    PixelModelDef *getPixelModel(const string &name)
    {
        auto it = pixelModels.find(name);
        return it == pixelModels.end() ? nullptr : &it->second;
    }

    BumpTypeDef *getBumpType(const string &name)
    {
        auto it = bumpTypes.find(name);
        return it == bumpTypes.end() ? nullptr : &it->second;
    }
};

struct VirtualPdnGraph
{
    int rows = 0;
    int cols = 0;
    int layers = 1;
    vector<int> offsets;
    vector<int> neighbors;

    static int nodeCount(int r, int c, int l)
    {
        return r * c * l;
    }

    int index(int r, int c, int l) const
    {
        return l * rows * cols + r * cols + c;
    }

    static VirtualPdnGraph buildGrid(int rows, int cols, int layers, bool connectZ)
    {
        VirtualPdnGraph g;
        g.rows = rows;
        g.cols = cols;
        g.layers = layers;

        const int n = rows * cols * layers;
        g.offsets.assign(static_cast<size_t>(n + 1), 0);

        for (int l = 0; l < layers; l++)
        {
            for (int r = 0; r < rows; r++)
            {
                for (int c = 0; c < cols; c++)
                {
                    int deg = 0;
                    if (c > 0)
                        deg++;
                    if (c + 1 < cols)
                        deg++;
                    if (r > 0)
                        deg++;
                    if (r + 1 < rows)
                        deg++;
                    if (connectZ)
                    {
                        if (l > 0)
                            deg++;
                        if (l + 1 < layers)
                            deg++;
                    }
                    int idx = l * rows * cols + r * cols + c;
                    g.offsets[static_cast<size_t>(idx + 1)] = deg;
                }
            }
        }

        for (int i = 1; i <= n; i++)
        {
            g.offsets[static_cast<size_t>(i)] += g.offsets[static_cast<size_t>(i - 1)];
        }
        g.neighbors.assign(static_cast<size_t>(g.offsets.back()), -1);

        for (int l = 0; l < layers; l++)
        {
            for (int r = 0; r < rows; r++)
            {
                for (int c = 0; c < cols; c++)
                {
                    int idx = l * rows * cols + r * cols + c;
                    int write = g.offsets[static_cast<size_t>(idx)];
                    if (c > 0)
                        g.neighbors[static_cast<size_t>(write++)] = idx - 1;
                    if (c + 1 < cols)
                        g.neighbors[static_cast<size_t>(write++)] = idx + 1;
                    if (r > 0)
                        g.neighbors[static_cast<size_t>(write++)] = idx - cols;
                    if (r + 1 < rows)
                        g.neighbors[static_cast<size_t>(write++)] = idx + cols;
                    if (connectZ)
                    {
                        if (l > 0)
                            g.neighbors[static_cast<size_t>(write++)] = idx - rows * cols;
                        if (l + 1 < layers)
                            g.neighbors[static_cast<size_t>(write++)] = idx + rows * cols;
                    }
                }
            }
        }

        return g;
    }

    int degree(int node) const
    {
        return offsets[static_cast<size_t>(node + 1)] - offsets[static_cast<size_t>(node)];
    }

    const int *neighborBegin(int node) const
    {
        return &neighbors[static_cast<size_t>(offsets[static_cast<size_t>(node)])];
    }

    const int *neighborEnd(int node) const
    {
        return &neighbors[static_cast<size_t>(offsets[static_cast<size_t>(node + 1)])];
    }
};

#endif
