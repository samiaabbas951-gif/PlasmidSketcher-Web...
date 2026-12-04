class Feature:
    def __init__(self, name, start, end, feature_type, color="blue", strand="forward"):
        self.name = name
        self.start = start
        self.end = end
        self.feature_type = feature_type
        self.color = color
        self.strand = strand

    def length(self):
        return self.end - self.start + 1


class FeatureManager:
    def __init__(self, plasmid_length):
        self.features = []
        self.plasmid_length = plasmid_length

    def add_feature(self, feature):
        if feature.start >= feature.end:
            print("Error: Start position must be smaller than End position.")
            return False

        if feature.end > self.plasmid_length:
            print("Error: Feature end is outside the plasmid.")
            return False

        for existing in self.features:
            if feature.start <= existing.end and feature.end >= existing.start:
                print("Warning: Feature overlaps with", existing.name)
                return False

        self.features.append(feature)
        print("Feature added:", feature.name)
        return True

    def edit_feature(self, name, new_start, new_end):
        for feature in self.features:
            if feature.name == name:
                feature.start = new_start
                feature.end = new_end
                print("Feature updated:", name)
                return True

        print("Feature not found:", name)
        return False

    def delete_feature(self, name):
        for feature in self.features:
            if feature.name == name:
                self.features.remove(feature)
                print("Feature deleted:", name)
                return True

        print("Feature not found:", name)
        return False
    def search_features(self, keyword):
        results = []

        for feature in self.features:
            if keyword.lower() in feature.name.lower():
                results.append(feature)

        return results

    def sort_features(self):
        return sorted(self.features, key=lambda feature: feature.start)
    def show_features(self):
        for feature in self.features:
            print(
            feature.name,
            "|",
            feature.feature_type,
            "|",
            feature.start,
            "-",
            feature.end,
            "|",
            feature.color,
            "|",
            feature.strand
)

manager = FeatureManager(5000)

gfp = Feature("GFP", 500, 1200, "Gene", "green", "forward")
ampr = Feature("AmpR", 1500, 2300, "Marker", "red", "reverse")
ori = Feature("Ori", 3000, 3500, "Origin", "blue", "forward")

manager.add_feature(gfp)
manager.add_feature(ampr)
manager.add_feature(ori)

print("\nFEATURES:")
manager.show_features()

print("\nTesting Edit:")
manager.edit_feature("GFP", 600, 1300)

print("\nAfter Edit:")
manager.show_features()

print("\nTesting Delete:")
manager.delete_feature("Ori")

print("\nAfter Delete:")
manager.show_features()
print("\nSearch for GFP:")
results = manager.search_features("GFP")

for feature in results:
    print(feature.name, "|", feature.start, "-", feature.end)


print("\nSorted Features:")
sorted_features = manager.sort_features()

for feature in sorted_features:
    print(feature.name, "|", feature.start, "-", feature.end)