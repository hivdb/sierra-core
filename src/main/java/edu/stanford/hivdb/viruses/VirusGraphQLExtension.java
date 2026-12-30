package edu.stanford.hivdb.viruses;

import graphql.schema.GraphQLCodeRegistry;

/** Adds fields to the GraphQL schema for a single virus */
public interface VirusGraphQLExtension {

	/** Data fetchers of the added fields, and of any others to be replaced */
	public default GraphQLCodeRegistry getExtendedCodonRegistry() {
		return GraphQLCodeRegistry.newCodeRegistry().build();
	}

	/**
	 * Additional types in the GraphQL schema definition language. Fields are
	 * added to existing types with, for example, `extend type SequenceAnalysis`.
	 */
	public default String getExtendedSchema() {
		return "";
	}

}
